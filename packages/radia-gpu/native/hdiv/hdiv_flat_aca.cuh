#include <cstdio>
// Flat-TET charge Gram compressed on the device by partial-pivot adaptive
// cross approximation. The host builds only geometric metadata: a cluster
// tree over the charge host elements (centre plus support radius, longest-axis
// median bisection) and HACApK-style box-gap admissibility on support boxes.
// A cluster ends as a leaf at leafSize charges, the indices HACApK counts; a host is never split.
// It is an independent partition, not the CPU HACApK leaf set. Every Gram
// entry, sigma, dense leaf and low-rank factor is generated and kept on the
// device; only per-leaf integer ranks/status and step counts cross D2H.
#pragma once
#include <functional>
#include <map>
#include <numeric>
#include "hdiv_flat_gram.cuh"
#include "hdiv_flat_expansion.cuh"
namespace radia_hmatrix_cuda {
// rankCapDense: a leaf that reaches maxRank unconverged is stored as an exact
// dense leaf of the same operator (counted); otherwise construction fails.
// expansionOrder: Chebyshev nodes per axis of the kernel expansion of far blocks; 0 runs ACA on Gram entries.
// With it, admissibility is max(width) <= eta gap on tight boxes, because interpolation needs both boxes separated.
struct FlatAcaOptions {
    double eps=0,eta=0;std::size_t leafSize=0,maxRank=0;bool rankCapDense=false;int expansionOrder=0;
    void validate()const{
        if(!std::isfinite(eps)||!(eps>0)||!(eps<1))throw std::invalid_argument("ACA eps must be finite in (0,1)");
        if(!std::isfinite(eta)||!(eta>0))throw std::invalid_argument("ACA admissibility eta must be finite and positive");
        if(!leafSize||leafSize>4096)throw std::invalid_argument("ACA leaf size must be in [1,4096] charges");
        if(!maxRank||maxRank>1024)throw std::invalid_argument("ACA max rank must be in [1,1024]");
        if(expansionOrder&&(expansionOrder<3||expansionOrder>hcaOrderCap))throw std::invalid_argument("Kernel expansion order must be in [3,8]");
    }
};
struct FlatAcaBlock {std::size_t row,column,rows,columns;bool admissible;std::size_t rowBox,columnBox;};
struct FlatAcaPartition {
    HostVector<HcaBox> boxes{HostFaultAllocator<HcaBox>("aca.boxes")};
    HostVector<std::size_t> permutation{HostFaultAllocator<std::size_t>("aca.permutation")};
    HostVector<FlatAcaBlock> blocks{HostFaultAllocator<FlatAcaBlock>("aca.blocks")};
    std::size_t elements=0,clusters=0;
};
// Validate the CPU plan before device allocation. Full diagonal squares
// and upper off-diagonal rectangles must be in bounds, disjoint and cover
// exactly the upper triangle when diagonal squares are counted by symmetry.
inline FlatAcaPartition sharedAcaPartition(std::size_t n, const HostVector<int>& permutation,
                                          const HostVector<int>& blocks) {
    if (permutation.size()!=n || blocks.empty() || blocks.size()%5)
        throw std::invalid_argument("Invalid shared ACA geometry dimensions");
    FlatAcaPartition result;
    result.elements=n;
    HostVector<unsigned char> seen(n,0);
    for (int value : permutation) {
        if (value<0 || std::size_t(value)>=n || seen[value]++)
            throw std::invalid_argument("Invalid shared ACA permutation");
        result.permutation.push_back(std::size_t(value));
    }
    struct Edge { std::size_t row, column, end; bool begin; };
    HostVector<Edge> edges;
    std::size_t covered=0;
    for (std::size_t offset=0; offset<blocks.size(); offset+=5) {
        const int *b=blocks.data()+offset;
        if (b[0]<0 || b[1]<0 || b[2]<1 || b[3]<1 || (b[4]!=0 && b[4]!=1))
            throw std::invalid_argument("Invalid shared ACA leaf");
        const auto row=std::size_t(b[0]), column=std::size_t(b[1]), rows=std::size_t(b[2]), cols=std::size_t(b[3]);
        if (row>=n || column>=n || rows>n-row || cols>n-column ||
            (row==column ? rows!=cols || b[4]!=0 : row+rows>column))
            throw std::invalid_argument("Invalid shared ACA leaf range");
        result.blocks.push_back({row,column,rows,cols,b[4]==1,0,0});
        edges.push_back({row,column,column+cols,true});
        edges.push_back({row+rows,column,column+cols,false});
        covered=flatSum(covered,row==column ? rows*(rows+1)/2 : rows*cols);
    }
    std::sort(edges.begin(),edges.end(),[](const Edge& a,const Edge& b) {
        if (a.row!=b.row) return a.row<b.row;
        return a.begin<b.begin;
    });
    std::map<std::size_t,std::size_t> active;
    for (const auto& e:edges) {
        if (!e.begin) { active.erase(e.column); continue; }
        const auto next=active.lower_bound(e.column);
        if ((next!=active.end() && next->first<e.end) ||
            (next!=active.begin() && std::prev(next)->second>e.column))
            throw std::invalid_argument("Overlapping shared ACA leaves");
        active.emplace_hint(next,e.column,e.end);
    }
    if (covered!=n*(n+1)/2) throw std::invalid_argument("Incomplete shared ACA upper triangle");
    return result;
}

// Geometry-only partition. Charges of one host element stay contiguous and in
// ascending input order; equal centres or zero extent end the split as a leaf.
inline FlatAcaPartition flatAcaPartition(const FlatBlock& block,const FlatAcaOptions& options){
    block.validate();options.validate();
    const auto n=block.charges();const std::size_t cellCount=block.cellCount(),faceCount=block.faceCount();
    constexpr std::size_t none=std::numeric_limits<std::size_t>::max();
    HostVector<std::size_t> cellElement(cellCount,none,HostFaultAllocator<std::size_t>("aca.cell-element")),
        faceElement(faceCount,none,HostFaultAllocator<std::size_t>("aca.face-element"));
    for(std::size_t a=0;a<n;++a)(block.kind[a]==0?cellElement:faceElement)[std::size_t(block.host[a])]=0;
    HostVector<double> centre{HostFaultAllocator<double>("aca.centre")},radius{HostFaultAllocator<double>("aca.radius")},tight{HostFaultAllocator<double>("aca.tight")};
    std::size_t elements=0;
    // Centre: corner mean; support radius: every geometry node (curved P2 nodes bound the curved host).
    auto addElement=[&](const double* V,int vertices,int nodes){
        double c[3]={0,0,0};for(int i=0;i<vertices;++i)for(int k=0;k<3;++k)c[k]+=V[3*i+k];
        for(int k=0;k<3;++k)c[k]/=vertices;double r=0;
        for(int i=0;i<nodes;++i){const double dx=V[3*i]-c[0],dy=V[3*i+1]-c[1],dz=V[3*i+2]-c[2];r=std::max(r,std::sqrt(dx*dx+dy*dy+dz*dz));}
        centre.insert(centre.end(),c,c+3);radius.push_back(r);return elements++;};
    // HEX lattices: the corner mean of nodes {0,2,6,8,18,20,24,26} ({0,2,6,8} on a quad), radius over all nodes.
    auto addHex=[&](const double* L,int corners){static constexpr int node[8]={0,2,6,8,18,20,24,26};double C[24];
        for(int i=0;i<corners;++i)for(int k=0;k<3;++k)C[3*i+k]=L[3*node[i]+k];
        double c[3]={0,0,0};for(int i=0;i<corners;++i)for(int k=0;k<3;++k)c[k]+=C[3*i+k];for(int k=0;k<3;++k)c[k]/=corners;double r=0;
        for(int i=0;i<(corners==8?27:9);++i){const double dx=L[3*i]-c[0],dy=L[3*i+1]-c[1],dz=L[3*i+2]-c[2];r=std::max(r,std::sqrt(dx*dx+dy*dy+dz*dz));}
        if(options.expansionOrder)for(int k=0;k<3;++k){double lo=L[k],hi=L[k];
            for(int i=1;i<(corners==8?27:9);++i){lo=std::min(lo,L[3*i+k]);hi=std::max(hi,L[3*i+k]);}
            tight.push_back(lo);tight.push_back(hi);}
        centre.insert(centre.end(),c,c+3);radius.push_back(r);return elements++;};
    for(std::size_t h=0;h<cellCount;++h)if(cellElement[h]!=none)cellElement[h]=block.hex?addHex(block.cells.data()+81*h,8)
        :addElement(block.cells.data()+block.cellStride()*h,4,int(block.cellStride()/3));
    for(std::size_t h=0;h<faceCount;++h)if(faceElement[h]!=none)faceElement[h]=block.hex?addHex(block.faces.data()+27*h,4)
        :addElement(block.faces.data()+block.faceStride()*h,3,int(block.faceStride()/3));
    HostVector<std::size_t> offsets(elements+1,0,HostFaultAllocator<std::size_t>("aca.charge-offsets")),members(n,0,HostFaultAllocator<std::size_t>("aca.charge-members"));
    auto elementOf=[&](std::size_t a){return (block.kind[a]==0?cellElement:faceElement)[std::size_t(block.host[a])];};
    for(std::size_t a=0;a<n;++a)++offsets[elementOf(a)+1];
    for(std::size_t e=0;e<elements;++e)offsets[e+1]+=offsets[e];
    {auto next=offsets;for(std::size_t a=0;a<n;++a)members[next[elementOf(a)]++]=a;}
    struct Node {std::size_t first,count,charge=0,charges=0,left=0,right=0;double lo[3],hi[3],width=0,tlo[3],thi[3],twidth=0;bool leaf=true;};
    HostVector<Node> nodes{HostFaultAllocator<Node>("aca.nodes")};
    HostVector<std::size_t> order(elements,0,HostFaultAllocator<std::size_t>("aca.order"));std::iota(order.begin(),order.end(),std::size_t(0));
    std::function<std::size_t(std::size_t,std::size_t)> build=[&](std::size_t first,std::size_t count)->std::size_t{
        Node node{first,count};double clo[3],chi[3];std::size_t nodeCharges=0;
        for(int k=0;k<3;++k){node.lo[k]=clo[k]=std::numeric_limits<double>::infinity();node.hi[k]=chi[k]=-std::numeric_limits<double>::infinity();}
        for(std::size_t i=first;i<first+count;++i){const auto e=order[i];nodeCharges+=offsets[e+1]-offsets[e];
            for(int k=0;k<3;++k){const double c=centre[3*e+k];clo[k]=std::min(clo[k],c);chi[k]=std::max(chi[k],c);
                node.lo[k]=std::min(node.lo[k],c-radius[e]);node.hi[k]=std::max(node.hi[k],c+radius[e]);}}
        double w=0;for(int k=0;k<3;++k)w+=(node.hi[k]-node.lo[k])*(node.hi[k]-node.lo[k]);node.width=std::sqrt(w);
        if(options.expansionOrder){double tw=0;
            for(int k=0;k<3;++k){node.tlo[k]=std::numeric_limits<double>::infinity();node.thi[k]=-std::numeric_limits<double>::infinity();
                for(std::size_t i=first;i<first+count;++i){node.tlo[k]=std::min(node.tlo[k],tight[6*order[i]+2*k]);node.thi[k]=std::max(node.thi[k],tight[6*order[i]+2*k+1]);}
                tw+=(node.thi[k]-node.tlo[k])*(node.thi[k]-node.tlo[k]);}
            node.twidth=std::sqrt(tw);}
        int axis=0;for(int k=1;k<3;++k)if(chi[k]-clo[k]>chi[axis]-clo[axis])axis=k;
        const auto index=nodes.size();nodes.push_back(node);
        if(nodeCharges<=options.leafSize||!(chi[axis]>clo[axis]))return index;
        std::sort(order.begin()+std::ptrdiff_t(first),order.begin()+std::ptrdiff_t(first+count),[&](std::size_t a,std::size_t b){
            const double ca=centre[3*a+axis],cb=centre[3*b+axis];return ca<cb||(ca==cb&&a<b);});
        const auto half=count/2;const auto left=build(first,half),right=build(first+half,count-half);
        nodes[index].leaf=false;nodes[index].left=left;nodes[index].right=right;return index;};
    build(0,elements);
    FlatAcaPartition result;result.elements=elements;result.clusters=nodes.size();
    HostVector<std::size_t> start(elements+1,0,HostFaultAllocator<std::size_t>("aca.order-start"));
    for(std::size_t i=0;i<elements;++i){const auto e=order[i];start[i+1]=start[i]+offsets[e+1]-offsets[e];
        result.permutation.insert(result.permutation.end(),members.begin()+std::ptrdiff_t(offsets[e]),members.begin()+std::ptrdiff_t(offsets[e+1]));}
    if(result.permutation.size()!=n)throw std::runtime_error("ACA partition does not cover every charge exactly once");
    for(auto& node:nodes){node.charge=start[node.first];node.charges=start[node.first+node.count]-node.charge;}
    if(options.expansionOrder)for(const auto& node:nodes){HcaBox box{};for(int k=0;k<3;++k){box.lo[k]=node.tlo[k];box.hi[k]=node.thi[k];}
        box.charge=node.charge;box.charges=node.charges;result.boxes.push_back(box);}
    auto separated=[&](const Node& s,const double* lo,const double* hi,double width){
        double gap=0;for(int k=0;k<3;++k){const double d=std::max({0.0,lo[k]-s.hi[k],s.lo[k]-hi[k]});gap+=d*d;}
        gap=std::sqrt(gap);return gap>0&&std::min(s.width,width)<=options.eta*gap;};
    // Every term of a low-rank ACA block must be smooth: the column cluster and the box hull of each of its images are
    // admissible against the row cluster. The list is closed under inversion, so the image of the row cluster is covered.
    // The kernel expansion takes no images (FlatAcaOracle refuses them), so its branch reads the direct boxes alone.
    auto admissible=[&](const Node& s,const Node& t){
        if(options.expansionOrder){double tgap=0;for(int k=0;k<3;++k){const double d=std::max({0.0,t.tlo[k]-s.thi[k],s.tlo[k]-t.thi[k]});tgap+=d*d;}
            tgap=std::sqrt(tgap);return tgap>0&&std::max(s.twidth,t.twidth)<=options.eta*tgap;}
        if(!separated(s,t.lo,t.hi,t.width))return false;
        for(const auto& image:block.images){double lo[3],hi[3];
            for(int k=0;k<3;++k){lo[k]=std::numeric_limits<double>::infinity();hi[k]=-std::numeric_limits<double>::infinity();}
            for(int corner=0;corner<8;++corner){
                const double x=corner&1?t.hi[0]:t.lo[0],y=corner&2?t.hi[1]:t.lo[1],z=corner&4?t.hi[2]:t.lo[2];
                const double p[3]={image.flip[0]*(image.c*x-image.s*y),image.flip[1]*(image.s*x+image.c*y),image.flip[2]*z};
                for(int k=0;k<3;++k){lo[k]=std::min(lo[k],p[k]);hi[k]=std::max(hi[k],p[k]);}}
            double width=0;for(int k=0;k<3;++k)width+=(hi[k]-lo[k])*(hi[k]-lo[k]);
            if(!separated(s,lo,hi,std::sqrt(width)))return false;}
        return true;};
    // Upper/diagonal blocks only: s precedes t in charge order whenever s != t.
    std::function<void(std::size_t,std::size_t)> split=[&](std::size_t si,std::size_t ti){
        const Node s=nodes[si],t=nodes[ti];
        if(si==ti){
            if(s.leaf){result.blocks.push_back({s.charge,s.charge,s.charges,s.charges,false,si,ti});return;}
            split(s.left,s.left);split(s.left,s.right);split(s.right,s.right);return;}
        if(admissible(s,t)){result.blocks.push_back({s.charge,t.charge,s.charges,t.charges,true,si,ti});return;}
        if(s.leaf&&t.leaf){result.blocks.push_back({s.charge,t.charge,s.charges,t.charges,false,si,ti});return;}
        if(s.leaf){split(si,t.left);split(si,t.right);return;}
        if(t.leaf){split(s.left,ti);split(s.right,ti);return;}
        split(s.left,t.left);split(s.left,t.right);split(s.right,t.left);split(s.right,t.right);};
    split(0,0);
    // Coverage: the upper triangle including the diagonal, each entry once.
    std::size_t covered=0;for(const auto& b:result.blocks)covered+=b.row==b.column?b.rows*(b.rows+1)/2:b.rows*b.columns;
    if(covered!=n*(n+1)/2)throw std::runtime_error("ACA block partition does not cover the upper Gram exactly once");
    return result;
}
// Per-leaf ACA state; offsets index the batch scratch. Norms stay on the device.
struct AcaLeafState {
    std::size_t row,column,rows,columns,u,v,residual,used;
    double frobenius2,maxAbs;int rank,status,pivotRow,steps,cap,factorRank,verifyResidual;
    // Host route only: where the leaf's hosts start in the permuted host list, and its work in the batch scratch.
    int rowHost,rowHosts,columnHost,columnHosts;std::size_t hostWork;
    std::size_t gramTile;
    bool gramTileReady;
    unsigned long long rowCycles, scanCycles, searchCycles, fillCycles, tileCycles, scanRows, tileEntries, scanVisits, stepCycles, scanEntries;
};
enum AcaStatus:int {acaActive=0,acaConverged=1,acaRankCap=2,acaNonfinite=3,acaDenseSmaller=4};
constexpr int acaThreads=128;
constexpr int acaHostLanes=32,acaHostWarps=acaThreads/acaHostLanes;
static_assert(acaThreads%acaHostLanes==0);
constexpr std::size_t acaNone=~std::size_t(0);  // device-safe "no index"
__device__ inline double acaEntry(const FlatDevice& d,const std::size_t* perm,const double* sigma,std::size_t i,std::size_t j){
    const auto a=perm[i],b=perm[j];return flatEntry(d,a,b)*((1./sigma[a])*(1./sigma[b]));
}
__device__ inline double acaBlockSum(double x,double* shared){
    shared[threadIdx.x]=x;__syncthreads();
    for(int s=acaThreads/2;s>0;s>>=1){if(int(threadIdx.x)<s)shared[threadIdx.x]+=shared[threadIdx.x+s];__syncthreads();}
    const double r=shared[0];__syncthreads();return r;
}
// Deterministic argmax: larger value wins, equal values keep the lower index.
__device__ inline void acaBlockArgmax(double& value,std::size_t& index,double* sv,std::size_t* si){
    sv[threadIdx.x]=value;si[threadIdx.x]=index;__syncthreads();
    for(int s=acaThreads/2;s>0;s>>=1){
        if(int(threadIdx.x)<s){const double o=sv[threadIdx.x+s];const auto oi=si[threadIdx.x+s];
            if(o>sv[threadIdx.x]||(o==sv[threadIdx.x]&&oi<si[threadIdx.x])){sv[threadIdx.x]=o;si[threadIdx.x]=oi;}}
        __syncthreads();}
    value=sv[0];index=si[0];__syncthreads();
}
// What one ACA step reads: Gram entries of the permuted charges.
struct AcaGramEntry {FlatDevice d;const std::size_t* perm;const double* sigma;
    __device__ double operator()(const AcaLeafState& L,std::size_t i,std::size_t j)const{return acaEntry(d,perm,sigma,L.row+i,L.column+j);}};
// The kernel between the Chebyshev nodes of two clusters; row and column name the clusters here.
struct AcaKernelEntry {HcaNodes e;const HcaBox* boxes;
    __device__ double operator()(const AcaLeafState& L,std::size_t i,std::size_t j)const{double a[3],b[3];
        hcaNode(e,boxes[L.row],int(i),a);hcaNode(e,boxes[L.column],int(j),b);
        const double dx=a[0]-b[0],dy=a[1]-b[1],dz=a[2]-b[2];return hexInvFourPi/sqrt(dx*dx+dy*dy+dz*dz);}};
// The product of low-rank factors, recompressed; row and column are the offsets of the factors here.
struct AcaFactorEntry {const double* factors;
    __device__ double operator()(const AcaLeafState& L,std::size_t i,std::size_t j)const{double sum=0.0;
        for(int r=0;r<L.factorRank;++r)sum+=factors[L.row+i+L.rows*r]*factors[L.column+j+L.columns*r];return sum;}};
// A row or column of a leaf, into out. Collective over the block.
template<class Entry>__device__ inline void acaReadRow(const Entry& entry,const AcaLeafState& L,std::size_t i,double*,double* out){
    for(auto j=std::size_t(threadIdx.x);j<L.columns;j+=acaThreads)out[j]=entry(L,i,j);__syncthreads();}
template<class Entry>__device__ inline void acaReadColumn(const Entry& entry,const AcaLeafState& L,std::size_t j,double*,double* out){
    for(auto r=std::size_t(threadIdx.x);r<L.rows;r+=acaThreads)out[r]=entry(L,r,j);__syncthreads();}
// Scalar Gram entries can dominate certification on narrow leaves. Fill a
// bounded tile across the CTA once, then reuse it for subsequent pivots and
// certificates. Norms still use every entry and the original reduction.
template<class Entry>
__device__ inline void acaPrepareCertificate(const Entry&,AcaLeafState&,double*){}
__device__ inline void acaPrepareCertificate(const AcaGramEntry& entry,AcaLeafState& L,double* scratch){
    if(!L.gramTile||L.gramTileReady)return;
    for(std::size_t n=threadIdx.x;n<L.rows*L.columns;n+=acaThreads)
        scratch[L.gramTile+n]=entry(L,n/L.columns,n%L.columns);
    __syncthreads();
    L.gramTileReady=true;
}
__device__ inline void acaReadRow(const AcaGramEntry& entry,const AcaLeafState& L,std::size_t i,double* scratch,double* out){
    for(std::size_t j=threadIdx.x;j<L.columns;j+=acaThreads)
        out[j]=L.gramTileReady?scratch[L.gramTile+i*L.columns+j]:entry(L,i,j);
    __syncthreads();
}
__device__ inline void acaReadColumn(const AcaGramEntry& entry,const AcaLeafState& L,std::size_t j,double* scratch,double* out){
    for(std::size_t i=threadIdx.x;i<L.rows;i+=acaThreads)
        out[i]=L.gramTileReady?scratch[L.gramTile+i*L.columns+j]:entry(L,i,j);
    __syncthreads();
}
// One host of the permuted charge order.
struct AcaHostStart {std::size_t start;int host,count;};
// One charge against every charge of a run of hosts. Near terms read the table. Far terms take the potential of the
// fixed charge at the quadrature points of each host once and contract it with that host's densities, so the double
// sum runs per host, where entry by entry it runs per charge of that host. Every term keeps the rule, the fold and the
// near test of hexTermEntry, so a value differs from hexEntry only by the order of the sum. Scaled like acaEntry.
template<bool Direct>__device__ inline void acaHostRow(const HexDevice& d,const double* sigma,std::size_t fixed,const AcaHostStart* hosts,int firstHost,int hostCount,std::size_t start,double* work,std::size_t hostStride,double* out){
    const int t=d.chargeHost[fixed];const bool cellT=hexCell(d,t);const int* ea=d.exponents+3*fixed;
    const int maxCount=d.order==2?27:8,levels=!Direct&&(!Direct&&d.type)?hexFarLevels+1:1;
    // A warp owns one host and writes its disjoint section of the row.
    // The point and charge sums within that host retain their original order.
    const int lane=int(threadIdx.x)%acaHostLanes,warp=int(threadIdx.x)/acaHostLanes;
    double* sum=work+std::size_t(warp)*hostStride;double* charge=sum+maxCount;
    const int imageCount=Direct?0:d.imageCount;
    if constexpr(Direct){
        const int n=d.out.n, count=cellT?n*n*n:n*n;
        const double* weights=hexFarWeights(d,0,t);
        for(int qt=lane;qt<count;qt+=acaHostLanes){
            const double xt[3]={d.out.x[qt%n],d.out.x[(qt/n)%n],cellT?d.out.x[qt/(n*n)]:0.0};
            charge[qt]=weights[qt]*hexDensity(d,t,ea,xt);
        }
        __syncwarp();
    }
    for(int index=firstHost+warp;index<firstHost+hostCount;index+=acaHostWarps){
        const AcaHostStart source=hosts[index];const int h=source.host,nS=d.count[h];const bool cellS=hexCell(d,h);
        for(int l=lane;l<nS;l+=acaHostLanes){const auto b=std::size_t(d.first[h]+l);double value=0.0;
            for(int img=0;img<=imageCount;++img)if(hexCandidate(d,t,h,img))value+=(img?d.images[img-1].sign:1.0)*hexTermEntry<Direct>(d,fixed,b,img);
            sum[l]=value;}
        __syncwarp();
        for(int level=0;level<levels;++level){
            bool used=false;
            for(int img=0;img<=imageCount&&!used;++img)if(!hexCandidate(d,t,h,img))
                used=((!Direct&&d.type)?hexFarLevel(d,t,h,img):0)==level||(img&&((!Direct&&d.type)?hexFarLevel(d,h,t,img):0)==level);
            if(!used)continue;
            const HexRule& R=hexFarRule(d,level);const int n1=R.n,npT=cellT?n1*n1*n1:n1*n1,npS=cellS?n1*n1*n1:n1*n1;
            const double* XT=hexFarPoints(d,level,t);const double* WT=hexFarWeights(d,level,t);
            const double* XS=hexFarPoints(d,level,h);const double* WS=hexFarWeights(d,level,h);
            double* potential=charge+npT;
            if constexpr(!Direct)for(int qt=lane;qt<npT;qt+=acaHostLanes){const double xt[3]={R.x[qt%n1],R.x[(qt/n1)%n1],cellT?R.x[qt/(n1*n1)]:0.0};
                charge[qt]=WT[qt]*hexDensity(d,t,ea,xt);}
            __syncwarp();
            for(int qs=lane;qs<npS;qs+=acaHostLanes){double value=0.0;double reverse[3];
                for(int img=0;img<=imageCount;++img){if(hexCandidate(d,t,h,img))continue;
                    const double sign=img?d.images[img-1].sign:1.0;
                    if(((!Direct&&d.type)?hexFarLevel(d,t,h,img):0)==level){double part=0.0;
                        for(int qt=0;qt<npT;++qt){double xm[3];if constexpr(Direct){xm[0]=XT[3*qt];xm[1]=XT[3*qt+1];xm[2]=XT[3*qt+2];}
                            else hexImagePoint(d,img,XT+3*qt,xm);
                            const double dx=xm[0]-XS[3*qs],dy=xm[1]-XS[3*qs+1],dz=xm[2]-XS[3*qs+2];const double r=sqrt(dx*dx+dy*dy+dz*dz);
                            if(r<1e-300)continue;part+=charge[qt]/r;}
                        value+=(img?0.5*sign:1.0)*part;}
                    if(img&&((!Direct&&d.type)?hexFarLevel(d,h,t,img):0)==level){double part=0.0;hexImagePoint(d,img,XS+3*qs,reverse);
                        for(int qt=0;qt<npT;++qt){const double dx=reverse[0]-XT[3*qt],dy=reverse[1]-XT[3*qt+1],dz=reverse[2]-XT[3*qt+2];
                            const double r=sqrt(dx*dx+dy*dy+dz*dz);if(r<1e-300)continue;part+=charge[qt]/r;}
                        value+=0.5*sign*part;}
                }
                potential[qs]=value*WS[qs];}
            __syncwarp();
            for(int l=lane;l<nS;l+=acaHostLanes){const int* eb=d.exponents+3*(std::size_t(d.first[h])+l);double value=0.0;
                for(int qs=0;qs<npS;++qs){const double xs[3]={R.x[qs%n1],R.x[(qs/n1)%n1],cellS?R.x[qs/(n1*n1)]:0.0};value+=potential[qs]*hexDensity(d,h,eb,xs);}
                sum[l]+=value*hexInvFourPi;}
            __syncwarp();
        }
        for(int l=lane;l<nS;l+=acaHostLanes){const auto b=std::size_t(d.first[h]+l);
            out[source.start-start+l]=sum[l]*((1./sigma[fixed])*(1./sigma[b]));}
        __syncwarp();
    }
    __syncthreads(); // Subsequent ACA steps read entries written by every warp.
}
// What one ACA step reads on HEX and mixed hosts. The Gram is symmetric, so a column is the row of its fixed charge.
template<bool Direct>struct AcaHostEntry {HexDevice d;const std::size_t* perm;const double* sigma;const AcaHostStart* hosts;std::size_t hostStride;};
template<bool Direct>__device__ inline void acaReadRow(const AcaHostEntry<Direct>& e,const AcaLeafState& L,std::size_t i,double* scratch,double* out){
    acaHostRow<Direct>(e.d,e.sigma,e.perm[L.row+i],e.hosts,L.columnHost,L.columnHosts,L.column,scratch+L.hostWork,e.hostStride,out);}
template<bool Direct>__device__ inline void acaReadColumn(const AcaHostEntry<Direct>& e,const AcaLeafState& L,std::size_t j,double* scratch,double* out){
    acaHostRow<Direct>(e.d,e.sigma,e.perm[L.column+j],e.hosts,L.rowHost,L.rowHosts,L.row,scratch+L.hostWork,e.hostStride,out);}
// Four warps test independent rows of a cached leaf. Each lane owns four
// lanes of the original block tree, preserving its accumulation order.
__device__ inline std::size_t acaScanTile(const AcaLeafState& L,const double* scratch,
                                         double limit,double* sv,std::size_t* si,
                                         unsigned long long& visited){
    const unsigned lane=threadIdx.x%32,warp=threadIdx.x/32;
    const double* U=scratch+L.u;const double* V=scratch+L.v;
    for(std::size_t first=0;first<L.rows;first+=acaThreads/32){
        const std::size_t row=first+warp;
        const bool active=row<L.rows&&scratch[L.used+row]==0.0;
        double partial[acaThreads/32]={};
        if(active){
            for(unsigned group=0;group<acaThreads/32;++group){
                for(std::size_t j=lane+32*group;j<L.columns;j+=acaThreads){
                    double r=scratch[L.gramTile+row*L.columns+j];
                    for(int k=0;k<L.rank;++k)r-=U[row+L.rows*k]*V[j+L.columns*k];
                    partial[group]+=r*r;
                }
            }
        }
        double norm2=(partial[0]+partial[2])+(partial[1]+partial[3]);
        for(int shift=16;shift>0;shift/=2)
            norm2+=__shfl_down_sync(0xffffffffu,norm2,shift);
        if(lane==0){
            si[warp]=active&&(!isfinite(norm2)||sqrt(norm2)>limit)?row:acaNone;
            sv[warp]=active?1.0:0.0;
        }
        __syncthreads();
        std::size_t candidate=acaNone;
        for(unsigned w=0;w<acaThreads/32;++w){
            visited+=static_cast<unsigned long long>(sv[w]);
            if(si[w]<candidate)candidate=si[w];
        }
        __syncthreads();
        if(candidate!=acaNone)return candidate;
    }
    return L.rows;
}
// Match the CPU ACA residual-row bound. A small update initiates a check;
// only scanning every unused residual row can certify the approximation.
template<class Entry>__device__ void acaLeafStep(Entry entry,AcaLeafState& L,double* scratch,double eps,double* sv,std::size_t* si,bool profile){
    std::size_t i=std::size_t(L.pivotRow);
    const std::size_t k=std::size_t(L.rank),rows=L.rows,columns=L.columns;
    double* U=scratch+L.u;double* V=scratch+L.v;double* R=scratch+L.residual;double* used=scratch+L.used;
    double best, maxAbs=L.maxAbs;
    std::size_t jstar;
    int bad=0;
    auto readResidual = [&] {
        best=-1.0;
        jstar=acaNone;
        double rowAbs=0.0,row2=0.0;
        const auto rowStart=profile?clock64():0;
        acaReadRow(entry,L,i,scratch,R);
        if(profile)L.rowCycles+=clock64()-rowStart;
        for(auto j=std::size_t(threadIdx.x);j<columns;j+=acaThreads){
            const double entryValue=R[j];
            if(!isfinite(entryValue))bad=1;
            rowAbs=fmax(rowAbs,fabs(entryValue));
            double residual=entryValue;
            for(std::size_t l=0;l<k;++l)residual-=U[i+rows*l]*V[j+columns*l];
            R[j]=residual;
            row2+=residual*residual;
            if(fabs(residual)>best){best=fabs(residual);jstar=j;}
        }
        const auto searchStart=profile?clock64():0;
        acaBlockArgmax(best,jstar,sv,si);
        if(profile)L.searchCycles+=clock64()-searchStart;
        {double flag=bad;std::size_t ignored=0;acaBlockArgmax(flag,ignored,sv,si);bad=flag>0;}
        {std::size_t ignored=0;acaBlockArgmax(rowAbs,ignored,sv,si);}
        maxAbs=fmax(maxAbs,rowAbs);
        const double norm=sqrt(acaBlockSum(row2,sv));
        if(!isfinite(norm))bad=1;
        return norm;
    };
    const double rowLimit=eps*sqrt(L.frobenius2)/sqrt(double(rows));
    const double selectedNorm=readResidual();
    if(!bad&&(L.verifyResidual||selectedNorm<=rowLimit)){
        // The factors are fixed during this scan. A row above the bound
        // becomes the next pivot and invalidates the previous certificates.
        const auto scanStart=profile?clock64():0;
        if(profile)++L.scanVisits;
        const auto tileStart=profile?clock64():0;
        const bool hadTile=L.gramTileReady;
        acaPrepareCertificate(entry,L,scratch);
        if(profile&&!hadTile&&L.gramTileReady){
            L.tileCycles+=clock64()-tileStart;
            L.tileEntries+=rows*columns;
        }
        std::size_t candidate=0;
        if(L.gramTileReady){
            unsigned long long visited=0;
            candidate=acaScanTile(L,scratch,rowLimit,sv,si,visited);
            if(profile){L.scanRows+=visited;L.scanEntries+=visited*columns;}
            if(candidate!=rows){i=candidate;readResidual();}
        }else for(;candidate<rows;++candidate){
            if(used[candidate]!=0.0)continue;
            if(profile){++L.scanRows;L.scanEntries+=columns;}
            i=candidate;
            const double norm=readResidual();
            if(bad||norm>rowLimit)break;
        }
        if(profile)L.scanCycles+=clock64()-scanStart;
        if(candidate==rows){
            if(threadIdx.x==0){L.status=acaConverged;L.maxAbs=maxAbs;++L.steps;}
            return;
        }
    }
    if(bad||!isfinite(best)){
        if(threadIdx.x==0)L.status=acaNonfinite;
        return;
    }
    if(L.rank>=L.cap||!(best>0.0)){
        if(threadIdx.x==0)L.status=acaRankCap;
        return;
    }
    const auto fillStart=profile?clock64():0;
    const double pivot=R[jstar];
    double nv2=0,nu2=0,columnAbs=0,nextBest=-1;std::size_t nextRow=acaNone;
    for(auto j=std::size_t(threadIdx.x);j<columns;j+=acaThreads){const double v=R[j]/pivot;V[j+columns*k]=v;nv2+=v*v;}
    acaReadColumn(entry,L,jstar,scratch,U+rows*k);
    for(auto r=std::size_t(threadIdx.x);r<rows;r+=acaThreads){
        const double e=U[r+rows*k];if(!isfinite(e))bad=1;columnAbs=fmax(columnAbs,fabs(e));
        double c=e;for(std::size_t l=0;l<k;++l)c-=U[r+rows*l]*V[jstar+columns*l];
        U[r+rows*k]=c;nu2+=c*c;
        if(r!=i&&used[r]==0.0&&fabs(c)>nextBest){nextBest=fabs(c);nextRow=r;}
    }
    if(profile)L.fillCycles+=clock64()-fillStart;
    nv2=acaBlockSum(nv2,sv);nu2=acaBlockSum(nu2,sv);
    {double flag=bad;std::size_t ignored=0;acaBlockArgmax(flag,ignored,sv,si);bad=flag>0;}
    {std::size_t ignored=0;acaBlockArgmax(columnAbs,ignored,sv,si);}
    acaBlockArgmax(nextBest,nextRow,sv,si);
    // ||S_k||_F^2 = ||S_{k-1}||_F^2 + 2 sum_l (u_l.u_k)(v_l.v_k) + ||u_k||^2 ||v_k||^2.
    double cross=0;
    for(std::size_t l=0;l<k;++l){double uu=0,vv=0;
        for(auto r=std::size_t(threadIdx.x);r<rows;r+=acaThreads)uu+=U[r+rows*l]*U[r+rows*k];
        for(auto j=std::size_t(threadIdx.x);j<columns;j+=acaThreads)vv+=V[j+columns*l]*V[j+columns*k];
        cross+=acaBlockSum(uu,sv)*acaBlockSum(vv,sv);}
    const double term=nu2*nv2,frobenius2=L.frobenius2+2*cross+term;
    const bool verifyResidual=sqrt(term)<eps*sqrt(frobenius2);
    if(threadIdx.x==0){
        used[i]=1.0;L.maxAbs=fmax(maxAbs,columnAbs);L.rank=int(k+1);++L.steps;L.frobenius2=frobenius2;
        if(bad||!isfinite(term)||!isfinite(frobenius2)||!(frobenius2>0))L.status=acaNonfinite;
        else if(std::size_t(L.rank)==(rows<columns?rows:columns))L.status=acaConverged;
        else if(nextRow==acaNone)L.status=acaConverged;
        // Factors of this rank already take as much as the dense leaf, and the rank only grows.
        else if(std::size_t(L.rank)*(rows+columns)>=rows*columns)L.status=acaDenseSmaller;
        else{
            L.verifyResidual=verifyResidual||L.rank>=L.cap;
            L.pivotRow=int(nextRow);
        }
    }
}
// Each CTA advances its own leaf. A uniform CTA barrier publishes the state
// before any thread enters the next step and reuses the step's work arrays.
constexpr unsigned acaStepsPerWindow=16;
template<class Entry>__global__ void acaWindow(Entry entry,AcaLeafState* leaves,double* scratch,double eps,
                                               unsigned steps,int* progress,bool profile=false){
    __shared__ double values[acaThreads];__shared__ std::size_t indices[acaThreads];
    __shared__ AcaLeafState state;
    if(threadIdx.x==0)state=leaves[blockIdx.x];
    __syncthreads();
    if(state.status!=acaActive)return;
    for(unsigned step=0;step<steps;++step){
        // Snapshot shared state before thread zero mutates its local copy.
        AcaLeafState local=state;
        __syncthreads();
        const auto stepStart=profile?clock64():0;
        acaLeafStep(entry,local,scratch,eps,values,indices,profile);
        if(profile)local.stepCycles+=clock64()-stepStart;
        if(threadIdx.x==0)state=local;
        __syncthreads();
        if(state.status!=acaActive)break;
    }
    if(threadIdx.x==0){
        leaves[blockIdx.x]=state;
        if(state.status==acaActive)atomicAdd(progress,1);
        atomicMax(progress+1,state.steps);
    }
}
__global__ void acaSigma(FlatDevice d,double* sigma,int* invalid){
    const auto a=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(a>=d.n)return;
    double value=0.0;if(!flatChargeScale(d,a,flatEntry(d,a,a),value)){atomicExch(invalid,1);return;}
    sigma[a]=value;
}
__global__ void acaReport(const AcaLeafState* leaves,std::size_t count,int* report){
    const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=count)return;
    report[2*i]=leaves[i].rank;report[2*i+1]=leaves[i].status;
}
constexpr unsigned acaProfileFields=12;
__global__ void acaPackProfile(const AcaLeafState* leaves,std::size_t count,unsigned long long* counters){
    const auto index=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(index>=count)return;
    const auto& s=leaves[index];
    const unsigned long long fields[acaProfileFields]={
        s.scanVisits!=0,s.scanVisits,s.scanRows,s.scanEntries,s.tileEntries,s.rowCycles,
        s.scanCycles,s.searchCycles,s.fillCycles,s.tileCycles,s.stepCycles,
        static_cast<unsigned long long>(s.steps)};
    for(unsigned field=0;field<acaProfileFields;++field)atomicAdd(counters+field,fields[field]);
}
inline void acaPrintProfile(const AcaLeafState* states,std::size_t count,std::size_t windows,
                            double uploadUs,cudaStream_t stream){
    unsigned long long measured[acaProfileFields]{};
    flatReserve(sizeof(measured),"ACA phase profile would exceed the GPU reserve");
    Buffer<unsigned long long> counters;counters.allocate(acaProfileFields);
    check(cudaMemsetAsync(counters.data,0,sizeof(measured),stream));
    acaPackProfile<<<unsigned((count+127)/128),128,0,stream>>>(states,count,counters.data);
    check(cudaGetLastError());check(cudaStreamSynchronize(stream));
    const auto downloadStart=std::chrono::steady_clock::now();
    check(cudaMemcpy(measured,counters.data,sizeof(measured),cudaMemcpyDeviceToHost));
    const double endpointUs=uploadUs+std::chrono::duration<double,std::micro>(
        std::chrono::steady_clock::now()-downloadStart).count();
    std::fprintf(stderr,"HDiv ACA profile leaves=%zu windows=%zu scan_leaves=%llu scan_visits=%llu scan_rows=%llu scan_entries=%llu tile_entries=%llu row_cycles=%llu scan_cycles=%llu pivot_cycles=%llu fill_cycles=%llu tile_cycles=%llu step_cycles=%llu leaf_steps=%llu endpoint_transfer_us=%.1f\\n",
        count,windows,measured[0],measured[1],measured[2],measured[3],measured[4],measured[5],
        measured[6],measured[7],measured[8],measured[9],measured[10],measured[11],endpointUs);
}
struct AcaFactorPackSpan {std::size_t uSource,vSource,uTarget,vTarget,uCount,vCount;};
__global__ void acaPackFactors(const AcaFactorPackSpan* spans,const double* source,double* target){
    const auto span=spans[blockIdx.x];
    for(std::size_t i=threadIdx.x;i<span.uCount;i+=blockDim.x)
        target[span.uTarget+i]=source[span.uSource+i];
    for(std::size_t i=threadIdx.x;i<span.vCount;i+=blockDim.x)
        target[span.vTarget+i]=source[span.vSource+i];
}
// A work item of the graded rule: two charges and an index into the block storage.
struct AcaTouchItem {std::size_t a,b,offset;};
template<int N,bool Face,bool Fp32>
__device__ double acaDenseTouchDirection(const radia_hdiv_python::P1ChargeSource& target,
        const radia_hdiv_python::P1ChargeSource& source,const double* x,const double* w,
        double* factors,double* potentials,int lane){
    double edges[3][3]={};
    for(int v=0;v<(Face?2:3);++v)
        for(int k=0;k<3;++k)edges[v][k]=target.vertices[3*(v+1)+k]-target.vertices[k];
    const double cross[3]={edges[0][1]*edges[1][2]-edges[0][2]*edges[1][1],
        edges[0][2]*edges[1][0]-edges[0][0]*edges[1][2],
        edges[0][0]*edges[1][1]-edges[0][1]*edges[1][0]};
    const double measure=Face?sqrt(cross[0]*cross[0]+cross[1]*cross[1]+cross[2]*cross[2]):
        fabs(cross[0]*edges[2][0]+cross[1]*edges[2][1]+cross[2]*edges[2][2]);
    constexpr int depth=Face?1:N;
    constexpr int points=N*N*depth;
    static_assert(points%32==0);
    double total=0.;
    for(int first=0;first<points;first+=32){
        const int pointIndex=first+lane;
        const int i=pointIndex/(N*depth),j=(pointIndex/depth)%N,l=pointIndex%depth;
        const double u=x[i],v=(1-u)*x[j],r=Face?0.:(1-u)*(1-x[j])*x[l];
        double point[3],mono=target.constant;
        for(int k=0;k<3;++k){
            point[k]=target.vertices[k]+u*edges[0][k]+v*edges[1][k]+r*edges[2][k];
            if(target.linear)mono+=target.gradient[k]*(point[k]-target.center[k]);
        }
        const double weight=w[i]*w[j]*(1-u)*(Face?1.:w[l]*(1-u)*(1-x[j]));
        factors[lane]=weight*mono;
        potentials[lane]=radia_hdiv_p1_diagonal::potentialAt(source,point);
        __syncwarp();
        // Keep the same fused multiply-add and the same lexicographic order as the scalar rule.
        if(lane==0)for(int k=0;k<32;++k){
            if constexpr(Fp32)total+=float(factors[k])*float(potentials[k]);
            else total+=factors[k]*potentials[k];
        }
        __syncwarp();
    }
    return total*measure*0.07957747154594766788;
}

template<bool Fp32> __global__ void acaDenseAffineTouch(const radia_hdiv_python::P1ChargeSource* p1,const double* sigma,
        const AcaTouchItem* items,const unsigned* count,double* coefficients,int* invalid,unsigned long long* pairCounts){
    __shared__ double x16[16],w16[16],x24[24],w24[24];
    __shared__ double factors[128],potentials[128];
    if(threadIdx.x==0)radia_hdiv_p1_diagonal::gradedRule(x16,w16);
    if(threadIdx.x==32)radia_hdiv_p1_diagonal::gradedRule(x24,w24);
    __syncthreads();
    const int lane=threadIdx.x%32,warp=threadIdx.x/32;
    const auto direction=[&](std::size_t a,std::size_t b){
        const auto& target=p1[a];const auto& source=p1[b];
        return target.kind?acaDenseTouchDirection<24,true,Fp32>(target,source,x24,w24,factors+32*warp,potentials+32*warp,lane):
            acaDenseTouchDirection<16,false,Fp32>(target,source,x16,w16,factors+32*warp,potentials+32*warp,lane);
    };
    for(unsigned item=4*blockIdx.x+warp;item<*count;item+=4*gridDim.x){
        const auto work=items[item];
        const double raw=direction(work.a,work.b);
        if(lane==0){
            if constexpr(Fp32)atomicAdd(pairCounts,1ULL);
            const double value=raw*((1./sigma[work.a])*(1./sigma[work.b]));
            const double total=coefficients[work.offset]+=value;  // after the image terms of the pair
            if(!isfinite(total))atomicExch(invalid,1);
        }
    }
}

// A dense leaf as a grid of directed host pairs.
struct AcaPairSpan {std::size_t row,column,rows,columns,offset,firstPair,rowHost,columnHost,columnHosts;};
// TET leaves, one host pair per thread. The pairs whose every term is far run first; the others go through a queue, so a
// launch holds work of one kind. Dense leaves and the blocks that ACA reads take the same path.
struct AcaFlatWork {const AcaPairSpan* spans;std::size_t count;const AcaHostStart* hosts;const std::size_t* perm;const double* sigma;double* out;int* invalid;};
// The two directed quadrature sums can round differently. Copy the upper
// triangle after every direct, image and graded term, before patch extraction.
__global__ void acaMirrorDiagonal(AcaFlatWork w){
    for(std::size_t k=blockIdx.x;k<w.count;k+=gridDim.x){
        const auto& s=w.spans[k];
        if(s.row!=s.column)continue;
        for(std::size_t e=threadIdx.x;e<s.rows*s.columns;e+=blockDim.x){
            const auto i=e/s.columns,j=e%s.columns;
            if(i>j)w.out[s.offset+e]=w.out[s.offset+j*s.columns+i];
        }
    }
}
struct AcaFlatPair {FlatRun target,source;std::size_t offset,columns;bool lower;};
__device__ inline AcaFlatPair acaFlatPair(const AcaFlatWork& w,std::size_t item){
    std::size_t lo=0,hi=w.count;while(hi-lo>1){const auto mid=(lo+hi)/2;if(w.spans[mid].firstPair<=item)lo=mid;else hi=mid;}
    const AcaPairSpan& s=w.spans[lo];const auto local=item-s.firstPair;
    const AcaHostStart t=w.hosts[s.rowHost+local/s.columnHosts],h=w.hosts[s.columnHost+local%s.columnHosts];
    const auto row=max(t.start,s.row),column=max(h.start,s.column);
    return {{w.perm+row,int(min(t.start+t.count,s.row+s.rows)-row)},{w.perm+column,int(min(h.start+h.count,s.column+s.columns)-column)},
        s.offset+(row-s.row)*s.columns+(column-s.column),s.columns,s.row==s.column && row>column};
}
__device__ inline void acaFlatStore(const AcaFlatWork& w,const AcaFlatPair& p,const double* block){
    for(int i=0;i<p.target.count;++i)for(int l=0;l<p.source.count;++l){
        const double value=block[i*p.source.count+l]*((1./w.sigma[p.target.charge[i]])*(1./w.sigma[p.source.charge[l]]));
        if(!isfinite(value))atomicExch(w.invalid,1);
        w.out[p.offset+i*p.columns+l]=value;}
}
template<class Real> __global__ void acaFlatFar(FlatDevice d,AcaFlatWork w,std::size_t first,std::size_t items,std::size_t* queued,unsigned* nearCount){
    const auto item=first+std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(item>=first+items)return;
    const AcaFlatPair p=acaFlatPair(w,item);
    if(p.lower)return; // skip whole host blocks below the diagonal, including near work
    if(flatOddMirrorZero(d,p.target.charge[0],p.source.charge[0]) ||
       !flatHostsFar(d,d.charges[p.target.charge[0]],d.charges[p.source.charge[0]])){queued[atomicAdd(nearCount,1u)]=item;return;}
    double block[flatHostCharges*flatHostCharges];for(int e=0;e<p.target.count*p.source.count;++e)block[e]=0.0;
    flatDirectedBlock<Real>(d,p.target,p.source,nullptr,flatLow,1.0,false,block,p.source.count);
    for(int k=0;k<d.imageCount;++k){const auto& m=d.images[k];const bool mirror=m.rotated==0.0;
        flatDirectedBlock<Real>(d,p.target,p.source,&m,flatLow,mirror?m.sign:0.5*m.sign,false,block,p.source.count);
        if(!mirror)flatDirectedBlock<Real>(d,p.source,p.target,&m,flatLow,0.5*m.sign,true,block,p.source.count);}
    acaFlatStore(w,p,block);
    if(d.fp32Pairs)atomicAdd(d.pairCounts,(unsigned long long)(p.target.count)*p.source.count);
}
constexpr unsigned acaFlatTouchCharges=9;  // a P1 host carries at most three charges
template<class Real> __global__ void acaFlatNear(FlatDevice d,AcaFlatWork w,const std::size_t* queued,unsigned first,unsigned items,AcaTouchItem* touching,unsigned* touchCount){
    const unsigned slot=blockIdx.x*blockDim.x+threadIdx.x;if(slot>=items)return;
    const AcaFlatPair p=acaFlatPair(w,queued[first+slot]);
    double block[flatHostCharges*flatHostCharges];
    const bool graded=flatHostBlock<Real>(d,p.target,p.source,block);
    acaFlatStore(w,p,block);
    if(d.fp32Pairs&&!graded)  // entries by the precision of their direct term
        atomicAdd(d.pairCounts+(flatDirectFp32(d,d.charges[p.target.charge[0]],d.charges[p.source.charge[0]])?0:1),(unsigned long long)(p.target.count)*p.source.count);
    if(!graded)return;
    for(int i=0;i<p.target.count;++i)for(int l=0;l<p.source.count;++l){
        std::size_t a=p.target.charge[i],b=p.source.charge[l];flatCanonicalPair(d,a,b);
        const auto at=atomicAdd(touchCount,1u);
        if(at>=acaFlatTouchCharges*items){atomicExch(w.invalid,1);return;}
        touching[at]={a,b,p.offset+i*p.columns+l};}
}
// All terms of one directed host pair. Each term, direct or image, reads the table when near; a far one evaluates its
// tensor block once, where entry by entry it would repeat the double sum for every charge pair. A far image term folds
// both directed blocks, like the entry route and the CPU GetHexSymBlock. Collective over the block.
__device__ inline void acaHostPairTerms(const HexDevice& d,int t,int h,int nT,int nS,double* sum,std::size_t blockEntries,int* invalid,bool fp32Pairs=false){
    double* block=sum+blockEntries;double* reverse=d.imageCount?block+blockEntries:block;double* work=reverse+blockEntries;
    for(int e=threadIdx.x;e<nT*nS;e+=blockDim.x)sum[e]=0.0;
    for(int img=0;img<=d.imageCount;++img){const double sign=img?d.images[img-1].sign:1.0;
        HexAdjacency adjacency;
        const int cls=fp32Pairs&&d.type&&img==0?hexClassify(d,t,h,adjacency,img):hexFarClass;
        if(fp32Pairs&&hexTetNearProducts(d,t,h,img,cls)){
            const int lo=min(t,h),hi=max(t,h);
            const bool lowerSource=t!=h&&radia_hdiv_typed::lowerHostIsSource(d.type[lo],d.type[hi]);
            const int target=lowerSource?hi:lo,source=lowerSource?lo:hi;
            const bool transposed=target!=t;
            hexTensorBlock(d,target,source,0,cls,d.count[target],d.count[source],work,block,invalid,true);
            __syncthreads();
            for(int e=threadIdx.x;e<nT*nS;e+=blockDim.x){
                const int i=e/nS,j=e%nS;
                sum[e]+=t==h?0.5*(block[e]+block[j*nT+i]):transposed?block[j*nT+i]:block[e];
            }
        }else if(hexCandidate(d,t,h,img)){
            for(int e=threadIdx.x;e<nT*nS;e+=blockDim.x)sum[e]+=sign*hexTermEntry(d,std::size_t(d.first[t]+e/nS),std::size_t(d.first[h]+e%nS),img);
        }else{
            hexTensorBlock(d,t,h,img,hexFarClass,nT,nS,work,block,invalid);__syncthreads();
            if(img){hexTensorBlock(d,h,t,img,hexFarClass,nS,nT,work,reverse,invalid);__syncthreads();}
            for(int e=threadIdx.x;e<nT*nS;e+=blockDim.x)sum[e]+=sign*(img?0.5*(block[e]+reverse[(e%nS)*nT+e/nS]):block[e]);
        }
        __syncthreads();}
}
// The charge scale of HEX and mixed hosts from the diagonal of each host's self block.
__global__ void __launch_bounds__(hexThreads) acaSigmaHosts(FlatDevice fd,double* sigma,std::size_t first,std::size_t items,double* scratch,std::size_t stride,std::size_t blockEntries,int* invalid){
    const HexDevice& d=fd.hexd;
    for(std::size_t item=first+blockIdx.x;item<first+items;item+=gridDim.x){const int h=int(item),n=d.count[h];
        double* sum=scratch+std::size_t(blockIdx.x)*stride;acaHostPairTerms(d,h,h,n,n,sum,blockEntries,invalid);
        for(int l=threadIdx.x;l<n;l+=blockDim.x){const auto a=std::size_t(d.first[h]+l);double value=0.0;
            if(!flatChargeScale(fd,a,sum[l*n+l],value))atomicExch(invalid,1);else sigma[a]=value;}
        __syncthreads();}
}
// HEX and mixed hosts, one directed host pair per item.
// Cost of one directed host pair: its far terms (an image term evaluates both directions) and whether each host is a cell.
// Scheduling only: each pair writes its own entries.
__global__ void acaPairCost(HexDevice d,const AcaHostStart* hosts,const AcaPairSpan* spans,std::size_t count,std::size_t pairs,unsigned char* cost,unsigned* order){
    const auto item=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(item>=pairs)return;
    std::size_t lo=0,hi=count;while(hi-lo>1){const auto mid=(lo+hi)/2;if(spans[mid].firstPair<=item)lo=mid;else hi=mid;}
    const AcaPairSpan s=spans[lo];const auto local=item-s.firstPair;
    const int t=hosts[s.rowHost+local/s.columnHosts].host,h=hosts[s.columnHost+local%s.columnHosts].host;
    int farTerms=0;for(int img=0;img<=d.imageCount;++img)if(!hexCandidate(d,t,h,img))farTerms+=img?2:1;
    cost[item]=static_cast<unsigned char>((farTerms<63?farTerms:63)<<2|(hexCell(d,t)?2:0)|(hexCell(d,h)?1:0));order[item]=unsigned(item);
}
__global__ void __launch_bounds__(hexThreads) acaDensePairs(HexDevice d,const AcaHostStart* hosts,const AcaPairSpan* spans,std::size_t count,const double* sigma,
        const unsigned* order,const std::size_t* perm,std::size_t first,std::size_t items,double* scratch,std::size_t stride,std::size_t blockEntries,double* coefficients,int* invalid,bool fp32Pairs,unsigned long long* pairCounts){
    for(std::size_t slot=first+blockIdx.x;slot<first+items;slot+=gridDim.x){const std::size_t item=order[slot];
        std::size_t lo=0,hi=count;while(hi-lo>1){const auto mid=(lo+hi)/2;if(spans[mid].firstPair<=item)lo=mid;else hi=mid;}
        const AcaPairSpan s=spans[lo];const auto local=item-s.firstPair;
        const AcaHostStart target=hosts[s.rowHost+local/s.columnHosts],source=hosts[s.columnHost+local%s.columnHosts];
        const int t=target.host,h=source.host,nT=d.count[t],nS=d.count[h];
        double* sum=scratch+std::size_t(blockIdx.x)*stride;acaHostPairTerms(d,t,h,nT,nS,sum,blockEntries,invalid,fp32Pairs);
        const auto row=max(target.start,s.row),column=max(source.start,s.column);
        const auto rows=min(target.start+target.count,s.row+s.rows)-row;
        const auto columns=min(source.start+source.count,s.column+s.columns)-column;
        if(fp32Pairs&&threadIdx.x==0){
            HexAdjacency adjacency;
            const bool useFloat=hexTetNearProducts(d,t,h,0,hexClassify(d,t,h,adjacency));
            atomicAdd(pairCounts+(useFloat?0:1),static_cast<unsigned long long>(rows*columns));
        }
        for(std::size_t e=threadIdx.x;e<rows*columns;e+=blockDim.x){
            const auto i=row+e/columns,j=column+e%columns,a=perm[i],b=perm[j];
            const auto lt=a-std::size_t(d.first[t]),ls=b-std::size_t(d.first[h]);
            if(lt>=std::size_t(nT)||ls>=std::size_t(nS)){atomicExch(invalid,1);continue;}
            const double value=sum[lt*nS+ls]*((1./sigma[a])*(1./sigma[b]));
            if(!isfinite(value))atomicExch(invalid,1);
            coefficients[s.offset+(i-s.row)*s.columns+j-s.column]=value;
        }
        __syncthreads();
    }
}
struct FlatAcaStats {
    std::size_t elements=0,clusters=0,denseLeaves=0,lowrankLeaves=0,admissibleBlocks=0,rankCapPromotions=0,storagePromotions=0,zeroRankLeaves=0,
        rankSum=0,maxRank=0,steps=0,factorCoefficients=0,denseCoefficients=0,batches=0,farPairs=0,midPairs=0,gradedPairs=0,
        farMicroseconds=0,midMicroseconds=0,gradedMicroseconds=0,acaMicroseconds=0,denseMicroseconds=0,
        kernelRankSum=0,momentCoefficients=0,momentMicroseconds=0,expansionOrder=0,
        hexReusedDirections=0,hexAcaSpecializedLeaves=0;
    bool structuredHexReuse=false;
};
// Compress before the resident plan exists (ranks size the plan), then
// materialize into the resident coefficients on its stream. Factors move D2D.
class FlatAcaOracle {
    const FlatBlock& block;FlatAcaOptions options;FlatAcaPartition partition;bool nearOnly=false;
    FlatPrepared prepared;Buffer<double> sigma;cudaStream_t stream=nullptr;
    struct Kept {std::size_t block,rank,chunk,u,v,state;};
    HostVector<Kept> kept{HostFaultAllocator<Kept>("aca.kept")};
    HostVector<HostUnique<Buffer<double>>> chunks{HostFaultAllocator<HostUnique<Buffer<double>>>("aca.chunks")};
    HostVector<std::size_t> rankOf{HostFaultAllocator<std::size_t>("aca.rank-of")};
    bool compressed=false;std::size_t activeBytes=0;
    HostVector<AcaHostStart> hostStarts{HostFaultAllocator<AcaHostStart>("aca.host-starts")};
    HostVector<std::size_t> hostAt{HostFaultAllocator<std::size_t>("aca.host-index")};Buffer<AcaHostStart> deviceHosts;
    Buffer<int> active;std::size_t statesBytes=0,reportBytes=0,activeCount=0,packBytes=0,peakPackBytes=0;
    // Upload the leaves of one batch, step them to the end and read back their (rank, status) pairs.
    template<class Entry>HostVector<int> runLeaves(const Entry& entry,const HostVector<AcaLeafState>& states,double eps,Buffer<double>& work,std::size_t scratch,bool cleared=false){
        const bool profile=std::getenv("RADIA_HDIV_ACA_PROFILE")!=nullptr;
        const auto transferStart=std::chrono::steady_clock::now();
        if(!cleared)check(cudaMemsetAsync(work.data,0,scratch*sizeof(double),stream));
        Buffer<AcaLeafState> deviceStates;deviceStates.upload(states);statesBytes+=checkedProduct(states.size(),sizeof(AcaLeafState));
        double transferUs=profile?std::chrono::duration<double,std::micro>(
            std::chrono::steady_clock::now()-transferStart).count():0.0;
        std::size_t windows=0;
        int running=int(states.size());
        // A step adds rank or retires one row, so rows + cap steps bound every leaf.
        std::size_t bound=0;for(const auto& s:states)bound=std::max(bound,s.rows+std::size_t(s.cap));
        int completedSteps=0;
        for(std::size_t step=0;running&&step<bound;){
            const unsigned window=unsigned(std::min<std::size_t>(acaStepsPerWindow,bound-step));
            check(cudaMemsetAsync(active.data,0,2*sizeof(int),stream));
            acaWindow<Entry><<<unsigned(states.size()),acaThreads,0,stream>>>(entry,deviceStates.data,work.data,eps,window,active.data,profile);
            check(cudaGetLastError());++launches;++windows;
            int progress[2]{};
            check(cudaMemcpyAsync(progress,active.data,2*sizeof(int),cudaMemcpyDeviceToHost,stream));
            check(cudaStreamSynchronize(stream));
            running=progress[0];completedSteps=std::max(completedSteps,progress[1]);
            activeCount+=sizeof(progress);step+=window;
        }
        stats.steps+=std::size_t(completedSteps);
        if(running)throw std::runtime_error("ACA did not terminate within its step bound");
        Buffer<int> report;report.allocate(2*states.size());
        acaReport<<<unsigned((states.size()+127)/128),128,0,stream>>>(deviceStates.data,states.size(),report.data);check(cudaGetLastError());++launches;
        HostVector<int> ranks(2*states.size(),0,HostFaultAllocator<int>("aca.report"));
        check(cudaMemcpyAsync(ranks.data(),report.data,ranks.size()*sizeof(int),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));
        reportBytes+=ranks.size()*sizeof(int);
        if(profile)acaPrintProfile(deviceStates.data,states.size(),windows,transferUs,stream);
        return ranks;
    }
    // Keep a converged leaf's factors, or count why it is stored dense. Returns whether it was kept.
    bool keepFactors(int rankValue,int status,std::size_t blockIndex,std::size_t state,std::size_t& chunkCount,HostVector<Kept>& batchKept){
        const auto rank=std::size_t(rankValue);const auto& b=partition.blocks[blockIndex];
        if(status==acaNonfinite)throw std::runtime_error("ACA produced a nonfinite pivot, entry or norm");
        if(status==acaRankCap){if(!options.rankCapDense)throw std::runtime_error("ACA leaf reached max_rank without converging");++stats.rankCapPromotions;return false;}
        if(status==acaDenseSmaller){++stats.storagePromotions;return false;}
        if(status!=acaConverged||rank>std::min(b.rows,b.columns))throw std::runtime_error("ACA leaf status or rank invalid");
        // Rank 0 means every row was negligible: the leaf is stored dense, never dropped.
        if(!rank){++stats.zeroRankLeaves;return false;}
        if(checkedProduct(rank,b.rows+b.columns)>=checkedProduct(b.rows,b.columns)){++stats.storagePromotions;return false;}
        batchKept.push_back({blockIndex,rank,chunks.size(),chunkCount,chunkCount+b.rows*rank,state});
        chunkCount+=rank*(b.rows+b.columns);rankOf[blockIndex]=rank;
        return true;
    }
    // U (rows x rank) and V (columns x rank) are leading slices of the scratch columns.
    void moveFactors(const HostVector<AcaLeafState>& states,const HostVector<Kept>& batchKept,const Buffer<double>& work,std::size_t chunkCount,std::size_t& live){
        if(!chunkCount)return;
        const auto factorBytes=checkedProduct(chunkCount,sizeof(double));
        const auto spanBytes=checkedProduct(batchKept.size(),sizeof(AcaFactorPackSpan));
        flatReserve(flatSum(factorBytes,spanBytes),"Flat ACA factor storage would exceed the GPU reserve");
        auto chunk=makeHostUnique<Buffer<double>>("aca.chunk");chunk->allocate(chunkCount);
        HostVector<AcaFactorPackSpan> spans{HostFaultAllocator<AcaFactorPackSpan>("aca.pack-spans")};
        spans.reserve(batchKept.size());
        for(const auto& k:batchKept){
            const auto& st=states[k.state];const auto& b=partition.blocks[k.block];
            spans.push_back({st.u,st.v,k.u,k.v,b.rows*k.rank,b.columns*k.rank});
        }
        Buffer<AcaFactorPackSpan> deviceSpans;
        deviceSpans.upload(spans);
        acaPackFactors<<<unsigned(spans.size()),128,0,stream>>>(deviceSpans.data,work.data,chunk->data);
        check(cudaGetLastError());++launches;
        check(cudaStreamSynchronize(stream));
        packBytes=flatSum(packBytes,spanBytes);peakPackBytes=std::max(peakPackBytes,spanBytes);
        live=flatSum(live,factorBytes);chunks.push_back(std::move(chunk));
        kept.insert(kept.end(),batchKept.begin(),batchKept.end());
    }
    // The hosts of the permuted charge order, and the host index at each permuted charge.
    void permutedHosts(HostVector<AcaHostStart>& hosts,HostVector<std::size_t>& hostAt)const{
        const auto n=block.charges();const int cellHosts=int(block.cellCount());
        hostAt.assign(n+1,0);
        for(std::size_t i=0;i<n;++i){const auto a=partition.permutation[i];const int g=block.kind[a]==0?block.host[a]:cellHosts+block.host[a];
            if(hosts.empty()||hosts.back().host!=g)hosts.push_back({i,g,0});
            ++hosts.back().count;
            hostAt[i]=hosts.size()-1;}
        hostAt[n]=hosts.size();
    }
    // The host list goes to the device once, for the rows of low-rank leaves and for the dense leaves.
    void uploadHosts(std::size_t& live){
        if(!hostStarts.empty())return;
        permutedHosts(hostStarts,hostAt);const auto bytes=checkedProduct(hostStarts.size(),sizeof(AcaHostStart));
        flatReserve(bytes,"Flat ACA host list would exceed the GPU reserve");
        deviceHosts.upload(hostStarts);transfers.push_back({"aca_host_starts","H2D",bytes});live=flatSum(live,bytes);
    }
    // The fixed charge's weights and the potential on one rule, with the summed row of one host.
    std::size_t hostRowWork()const{const auto& d=prepared.hexPrepared.d;std::size_t points=std::size_t(d.out.n)*d.out.n*d.out.n;
        for(int k=0;k<hexFarLevels;++k)points=std::max(points,std::size_t(d.farLevel[k].n)*d.farLevel[k].n*d.farLevel[k].n);
        return (prepared.hexPrepared.order==2?27:8)+2*points;}
    std::size_t processors()const{int gpu=0;check(cudaGetDevice(&gpu));cudaDeviceProp properties;check(cudaGetDeviceProperties(&properties,gpu));
        return std::size_t(std::max(properties.multiProcessorCount,1));}
    // Far blocks from the kernel at the Chebyshev nodes of their clusters, batch by batch: ACA on K, the moments times
    // its factors, then ACA on that product, which also proves the block low rank at the requested tolerance.
    void compressExpansion(const HostVector<std::size_t>& admissible,std::size_t& live,std::size_t& peakScratch){
        const int n1=options.expansionOrder,q=n1*n1*n1;const HcaNodes nodes=hcaNodes(n1);const HexDevice hd=prepared.device().hexd;
        stats.expansionOrder=std::size_t(n1);
        HostVector<HcaBox> boxes=partition.boxes;HostVector<unsigned char> used(boxes.size(),0,HostFaultAllocator<unsigned char>("aca.box-used"));
        for(const auto b:admissible){used[partition.blocks[b].rowBox]=1;used[partition.blocks[b].columnBox]=1;}
        std::size_t tableSize=0;for(std::size_t b=0;b<boxes.size();++b)if(used[b]){boxes[b].table=tableSize;tableSize=flatSum(tableSize,checkedProduct(boxes[b].charges,std::size_t(q)));}
        stats.momentCoefficients=tableSize;
        uploadHosts(live);const auto& hosts=hostStarts;
        HostVector<HcaMomentItem> items{HostFaultAllocator<HcaMomentItem>("aca.moment-items")};
        for(std::size_t b=0;b<boxes.size();++b)if(used[b])for(auto h=hostAt[boxes[b].charge];h<hostAt[boxes[b].charge+boxes[b].charges];++h)items.push_back({b,hosts[h].start,hosts[h].host});
        const std::size_t blocks=processors(),maxCount=hd.order==2?27:8,nOut=std::size_t(hd.out.n)*hd.out.n*hd.out.n,stride=nOut*(maxCount+3*n1);
        const std::size_t expansionBytes=flatSum(flatSum(checkedProduct(tableSize,sizeof(double)),checkedProduct(boxes.size(),sizeof(HcaBox))),
            flatSum(checkedProduct(items.size(),sizeof(HcaMomentItem)),checkedProduct(checkedProduct(blocks,stride),sizeof(double))));
        flatReserve(expansionBytes,"Kernel expansion moments would exceed the GPU reserve");
        Buffer<double> moments;moments.allocate(tableSize);
        Buffer<HcaBox> deviceBoxes;deviceBoxes.upload(boxes);transfers.push_back({"hca_boxes","H2D",checkedProduct(boxes.size(),sizeof(HcaBox))});
        {const auto started=std::chrono::steady_clock::now();
            Buffer<HcaMomentItem> deviceItems;deviceItems.upload(items);transfers.push_back({"hca_moment_items","H2D",checkedProduct(items.size(),sizeof(HcaMomentItem))});
            Buffer<double> scratch;scratch.allocate(checkedProduct(blocks,stride));
            HexLaunchPace pace(blocks);
            for(std::size_t item=0;item<items.size();){const auto here=pace.begin(items.size()-item);
                hcaMoments<<<unsigned(std::min(blocks,here)),hexThreads,0,stream>>>(hd,nodes,deviceBoxes.data,deviceItems.data,sigma.data,item,here,scratch.data,stride,moments.data,prepared.invalid.data);
                check(cudaGetLastError());check(cudaStreamSynchronize(stream));++launches;pace.end();item+=here;}
            if((invalidCode=prepared.flag(stream,transfers,"hca_moment_flag"))!=0)throw std::runtime_error("Kernel expansion produced a nonfinite moment");
            stats.momentMicroseconds=std::size_t(std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-started).count());}
        const std::size_t kernelRank=std::min(options.maxRank,std::size_t(q)/2+1),kernelNeed=2*std::size_t(q)*kernelRank+2*std::size_t(q),batchDoubles=batchScratchBytes/sizeof(double);
        std::size_t spanBytes=0;
        for(std::size_t first=0;first<admissible.size();){
            HostVector<AcaLeafState> states{HostFaultAllocator<AcaLeafState>("aca.states")};std::size_t scratch=0,factorBound=0;
            for(;first<admissible.size();++first){const auto& b=partition.blocks[admissible[first]];
                const auto reach=checkedProduct(b.rows+b.columns,std::min({kernelRank,b.rows,b.columns}));
                if(!states.empty()&&(scratch+kernelNeed>batchDoubles||factorBound+reach>batchDoubles))break;
                const auto u=scratch,v=u+std::size_t(q)*kernelRank,r=v+std::size_t(q)*kernelRank;
                states.push_back(AcaLeafState{b.rowBox,b.columnBox,std::size_t(q),std::size_t(q),u,v,r,r+q,0.,0.,0,acaActive,0,0,int(kernelRank),0});
                scratch+=kernelNeed;factorBound+=reach;}
            const auto firstLeaf=first-states.size();
            const auto kernelBytes=checkedProduct(scratch,sizeof(double))+checkedProduct(states.size(),sizeof(AcaLeafState)+2*sizeof(int));
            flatReserve(kernelBytes,"Kernel expansion batch scratch would exceed the GPU reserve");peakScratch=std::max(peakScratch,flatSum(kernelBytes,expansionBytes));
            Buffer<double> work;work.allocate(scratch);
            const auto kernelRanks=runLeaves(AcaKernelEntry{nodes,deviceBoxes.data},states,options.eps*hcaKernelEps,work,scratch);
            // Moments times the factors of K, for each leaf that converged; the others are stored dense and counted.
            HostVector<HcaProductSpan> spans{HostFaultAllocator<HcaProductSpan>("aca.product-spans")};
            HostVector<AcaLeafState> factorStates{HostFaultAllocator<AcaLeafState>("aca.factor-states")};HostVector<std::size_t> factorBlock{HostFaultAllocator<std::size_t>("aca.factor-block")};
            std::size_t productSize=0,factorScratch=0;
            for(std::size_t s=0;s<states.size();++s){const auto rank=std::size_t(kernelRanks[2*s]);const int status=kernelRanks[2*s+1];const auto index=admissible[firstLeaf+s];
                const auto& b=partition.blocks[index];
                // A leaf whose K did not compress is stored dense, for the reason keepFactors counts.
                if(status!=acaConverged||!rank){std::size_t none=0;HostVector<Kept> unused{HostFaultAllocator<Kept>("aca.batch-kept")};
                    keepFactors(int(rank),status,index,s,none,unused);continue;}
                stats.kernelRankSum+=rank;
                const auto outU=productSize,outV=outU+b.rows*rank;productSize=outV+b.columns*rank;
                spans.push_back({b.rows,rank,boxes[b.rowBox].table,states[s].u,outU});spans.push_back({b.columns,rank,boxes[b.columnBox].table,states[s].v,outV});
                const auto slots=std::min({rank,b.rows,b.columns}),u=factorScratch,v=u+b.rows*slots,r=v+b.columns*slots;
                factorStates.push_back(AcaLeafState{outU,outV,b.rows,b.columns,u,v,r,r+b.columns,0.,0.,0,acaActive,0,0,int(slots),int(rank)});
                factorBlock.push_back(index);factorScratch=r+b.columns+b.rows;
            }
            if(spans.empty()){++stats.batches;continue;}
            const auto factorBytes=flatSum(flatSum(checkedProduct(productSize,sizeof(double)),checkedProduct(factorScratch,sizeof(double))),checkedProduct(checkedProduct(spans.size(),sizeof(HcaProductSpan))+factorStates.size(),sizeof(AcaLeafState)+2*sizeof(int)));
            flatReserve(factorBytes,"Kernel expansion factors would exceed the GPU reserve");peakScratch=std::max(peakScratch,flatSum(flatSum(kernelBytes,factorBytes),expansionBytes));
            Buffer<double> product;product.allocate(productSize);
            {Buffer<HcaProductSpan> deviceSpans;deviceSpans.upload(spans);spanBytes+=checkedProduct(spans.size(),sizeof(HcaProductSpan));
                HexLaunchPace pace(blocks);
                for(std::size_t item=0;item<spans.size();){const auto here=pace.begin(spans.size()-item);
                    hcaProduct<<<unsigned(std::min(blocks,here)),hexThreads,0,stream>>>(deviceSpans.data,q,moments.data,work.data,product.data,item,here);
                    check(cudaGetLastError());check(cudaStreamSynchronize(stream));++launches;pace.end();item+=here;}}
            Buffer<double> factorWork;factorWork.allocate(factorScratch);
            const auto ranks=runLeaves(AcaFactorEntry{product.data},factorStates,options.eps,factorWork,factorScratch);
            std::size_t chunkCount=0;HostVector<Kept> batchKept{HostFaultAllocator<Kept>("aca.batch-kept")};
            // The cap here is the rank of the factors, which reproduce the product exactly when reached.
            for(std::size_t s=0;s<factorStates.size();++s)keepFactors(ranks[2*s],ranks[2*s+1]==acaRankCap?acaConverged:ranks[2*s+1],factorBlock[s],s,chunkCount,batchKept);
            moveFactors(factorStates,batchKept,factorWork,chunkCount,live);
            ++stats.batches;
        }
        if(spanBytes)transfers.push_back({"hca_product_spans","H2D",spanBytes});
    }
    // Every host pair of the blocks, written row by row into out. Near pairs wait in a queue of one far launch.
    std::size_t fillFlatPairs(HostVector<AcaPairSpan>& spans,const std::size_t* devicePermutation,double* out,cudaStream_t on){
        std::size_t pairs=0;
        for(auto& s:spans){s.rowHost=hostAt[s.row];s.columnHost=hostAt[s.column];s.columnHosts=hostAt[s.column+s.columns-1]+1-s.columnHost;
            s.firstPair=pairs;pairs=flatSum(pairs,checkedProduct(hostAt[s.row+s.rows-1]+1-s.rowHost,s.columnHosts));}
        constexpr std::size_t batch=std::size_t(1)<<19;constexpr unsigned nearBatch=1u<<15;
        const auto capacity=std::min(batch,pairs),touchCapacity=std::min<std::size_t>(nearBatch,capacity)*acaFlatTouchCharges;
        const auto bytes=flatSum(checkedProduct(spans.size(),sizeof(AcaPairSpan)),checkedProduct(capacity,sizeof(std::size_t))+touchCapacity*sizeof(AcaTouchItem)+2*sizeof(unsigned));
        flatReserve(bytes,"TET host pair queue would exceed the GPU reserve");ownedBytes=std::max(ownedBytes,flatSum(activeBytes,bytes));
        Buffer<AcaPairSpan> deviceSpans;deviceSpans.upload(spans);pairSpanBytes=flatSum(pairSpanBytes,checkedProduct(spans.size(),sizeof(AcaPairSpan)));
        Buffer<std::size_t> queued;queued.allocate(capacity);Buffer<AcaTouchItem> touching;touching.allocate(touchCapacity);Buffer<unsigned> counts;counts.allocate(2);
        const FlatDevice device=prepared.device();const AcaFlatWork work{deviceSpans.data,spans.size(),deviceHosts.data,devicePermutation,sigma.data,out,prepared.invalid.data};
        const auto touchGrid=unsigned(4*processors());
        const auto read=[&](int which){unsigned value=0;check(cudaMemcpyAsync(&value,counts.data+which,sizeof(value),cudaMemcpyDeviceToHost,on));
            check(cudaStreamSynchronize(on));pairCountBytes=flatSum(pairCountBytes,sizeof(value));return value;};
        for(std::size_t first=0;first<pairs;first+=batch){const auto here=std::min(batch,pairs-first);
            check(cudaMemsetAsync(counts.data,0,sizeof(unsigned),on));
            if(device.fp32Pairs)acaFlatFar<float><<<unsigned((here+127)/128),128,0,on>>>(device,work,first,here,queued.data,counts.data);
            else acaFlatFar<double><<<unsigned((here+127)/128),128,0,on>>>(device,work,first,here,queued.data,counts.data);
            check(cudaGetLastError());++launches;
            const auto nearPairs=read(0);
            for(unsigned item=0;item<nearPairs;item+=nearBatch){const auto count=std::min(nearBatch,nearPairs-item);
                check(cudaMemsetAsync(counts.data+1,0,sizeof(unsigned),on));
                if(device.fp32Pairs)acaFlatNear<float><<<(count+127)/128,128,0,on>>>(device,work,queued.data,item,count,touching.data,counts.data+1);
                else acaFlatNear<double><<<(count+127)/128,128,0,on>>>(device,work,queued.data,item,count,touching.data,counts.data+1);
                check(cudaGetLastError());++launches;
                const auto touch=read(1);if(!touch)continue;
                if(touch>touchCapacity)throw std::runtime_error("TET touching pair queue overflow");
                if(device.fp32Pairs)acaDenseAffineTouch<true><<<touchGrid,128,0,on>>>(device.p1,sigma.data,touching.data,counts.data+1,out,prepared.invalid.data,device.pairCounts);
                else acaDenseAffineTouch<false><<<touchGrid,128,0,on>>>(device.p1,sigma.data,touching.data,counts.data+1,out,prepared.invalid.data,nullptr);
                check(cudaGetLastError());check(cudaStreamSynchronize(on));++launches;}}
        if(std::any_of(spans.begin(),spans.end(),[](const AcaPairSpan& s){return s.row==s.column;})){
            acaMirrorDiagonal<<<unsigned(std::min<std::size_t>(spans.size(),65535)),128,0,on>>>(work);
            check(cudaGetLastError());++launches;
        }
        return bytes;
    }
    std::size_t pairSpanBytes=0,pairCountBytes=0;
    // A TET leaf is evaluated whole before its pivots, so one that would not fit a tile is halved between two hosts.
    static constexpr std::size_t maxTileEntries=std::size_t(1)<<22;
    void splitLargeLeaves(){
        decltype(partition.blocks) blocks;
        const auto split=[&](const auto& self,const auto& b)->void{
            if(b.admissible&&b.rows>maxTileEntries/b.columns){const bool byRow=b.rows>=b.columns;
                const auto start=byRow?b.row:b.column,count=byRow?b.rows:b.columns,cut=hostStarts[hostAt[start+count/2]].start;
                if(cut>start){auto low=b,high=b;
                    if(byRow){low.rows=cut-start;high.row=cut;high.rows=count-low.rows;}
                    else{low.columns=cut-start;high.column=cut;high.columns=count-low.columns;}
                    self(self,low);self(self,high);return;}}
            blocks.push_back(b);};
        for(const auto& b:partition.blocks)split(split,b);
        partition.blocks=std::move(blocks);
    }
    void fillDenseFlat(const Plan& p,double* coefficients,const std::size_t* devicePermutation,cudaStream_t residentStream){
        std::size_t hostBytes=0;uploadHosts(hostBytes);
        HostVector<AcaPairSpan> spans{HostFaultAllocator<AcaPairSpan>("aca.dense-pair-spans")};
        for(const auto& s:p.deferredDense)spans.push_back({s.row,s.column,s.rows,s.columns,s.offset,0,0,0,0});
        fillFlatPairs(spans,devicePermutation,coefficients,residentStream);
    }
    // Host metadata only: the permuted hosts and, per dense leaf, its host ranges. Their product enumerates the work.
    std::size_t hostBlockEntries()const{const std::size_t maxCount=prepared.hexPrepared.order==2?27:8;return maxCount*maxCount;}
    // The summed block, one directed block, its reverse with images, and the tensor scratch.
    std::size_t hostStride()const{const auto& h=prepared.hexPrepared;const std::size_t maxCount=h.order==2?27:8,nOut=std::size_t(h.d.out.n)*h.d.out.n*h.d.out.n;
        std::size_t work=nOut*3*maxCount;
        if(block.fp32Pairs&&h.d.type){
            const auto nearOrder=std::size_t(h.d.nearOut.n);
            const auto cell=std::size_t(h.d.nearCell.n?h.d.nearCell.n:h.d.nearOut.n);
            const auto nearPoints=std::max(nearOrder*nearOrder,cell*cell*cell);
            std::size_t farPoints=nOut;
            for(const auto& rule:h.d.farLevel)
                farPoints=std::max(farPoints,std::size_t(rule.n)*rule.n*rule.n);
            work=std::max(work,std::size_t(hexGradedCoeff(h.order))+
                (h.d.innerSwitch>0.0?farPoints*maxCount:0)+nearPoints*2*maxCount);
        }
        return hostBlockEntries()*(h.d.imageCount?3:2)+work;}
    void fillSigmaHosts(const FlatDevice& device){
        const std::size_t blockEntries=hostBlockEntries(),stride=hostStride(),blocks=processors(),hosts=std::size_t(prepared.hexPrepared.d.hosts);
        flatReserve(checkedProduct(checkedProduct(blocks,stride),sizeof(double)),"Flat ACA charge scale would exceed the GPU reserve");
        Buffer<double> scratch;scratch.allocate(checkedProduct(blocks,stride));
        HexLaunchPace pace(blocks);
        for(std::size_t item=0;item<hosts;){const auto here=pace.begin(hosts-item);
            acaSigmaHosts<<<unsigned(std::min(blocks,here)),hexThreads,0,stream>>>(device,sigma.data,item,here,scratch.data,stride,blockEntries,prepared.invalid.data);
            check(cudaGetLastError());check(cudaStreamSynchronize(stream));++launches;pace.end();item+=here;}
    }
    void fillDenseHosts(const Plan& p,double* coefficients,const std::size_t* devicePermutation,cudaStream_t residentStream){
        std::size_t hostBytes=0;uploadHosts(hostBytes);const auto& hosts=hostStarts;
        HostVector<AcaPairSpan> spans{HostFaultAllocator<AcaPairSpan>("aca.dense-pair-spans")};std::size_t pairs=0;
        for(const auto& s:p.deferredDense){const auto rowHost=hostAt[s.row],columnHost=hostAt[s.column];
            const auto rowHosts=hostAt[s.row+s.rows-1]+1-rowHost,columnHosts=hostAt[s.column+s.columns-1]+1-columnHost;
            spans.push_back({s.row,s.column,s.rows,s.columns,s.offset,pairs,rowHost,columnHost,columnHosts});pairs=flatSum(pairs,checkedProduct(rowHosts,columnHosts));}
        const std::size_t blockEntries=hostBlockEntries(),stride=hostStride();
        const std::size_t blocks=processors();
        flatReserve(flatSum(checkedProduct(spans.size(),sizeof(AcaPairSpan)),checkedProduct(checkedProduct(blocks,stride),sizeof(double))),
            "Flat ACA dense host pairs would exceed the GPU reserve");
        Buffer<AcaPairSpan> deviceSpans;deviceSpans.upload(spans);transfers.push_back({"aca_dense_pair_spans","H2D",checkedProduct(spans.size(),sizeof(AcaPairSpan))});
        Buffer<double> scratch;scratch.allocate(checkedProduct(blocks,stride));
        // A launch waits for its slowest pair: costly pairs run first and together, as the HEX pair table does.
        if(pairs>std::size_t(INT_MAX))throw std::runtime_error("ACA dense host pairs exceed the work sort");
        Buffer<unsigned char> cost,sortedCost;Buffer<unsigned> unordered,order;
        {std::size_t sortBytes=0;check(cub::DeviceRadixSort::SortPairsDescending(nullptr,sortBytes,cost.data,sortedCost.data,unordered.data,order.data,int(pairs),0,8,residentStream));
            flatReserve(flatSum(checkedProduct(pairs,2*(sizeof(unsigned char)+sizeof(unsigned))),sortBytes),"Flat ACA dense pair order would exceed the GPU reserve");
            cost.allocate(pairs);sortedCost.allocate(pairs);unordered.allocate(pairs);order.allocate(pairs);
            acaPairCost<<<unsigned((pairs+127)/128),128,0,residentStream>>>(prepared.hexPrepared.d,deviceHosts.data,deviceSpans.data,spans.size(),pairs,cost.data,unordered.data);
            check(cudaGetLastError());++launches;
            Buffer<unsigned char> temporary;temporary.allocate(std::max<std::size_t>(1,sortBytes));
            check(cub::DeviceRadixSort::SortPairsDescending(temporary.data,sortBytes,cost.data,sortedCost.data,unordered.data,order.data,int(pairs),0,8,residentStream));++launches;
            check(cudaStreamSynchronize(residentStream));}
        HexLaunchPace pace(blocks);
        for(std::size_t item=0;item<pairs;){const auto here=pace.begin(pairs-item);
            acaDensePairs<<<unsigned(std::min(blocks,here)),hexThreads,0,residentStream>>>(prepared.hexPrepared.d,deviceHosts.data,deviceSpans.data,spans.size(),sigma.data,order.data,devicePermutation,item,here,scratch.data,stride,blockEntries,coefficients,prepared.invalid.data,block.fp32Pairs,prepared.pairCounts.data);
            check(cudaGetLastError());check(cudaStreamSynchronize(residentStream));++launches;pace.end();item+=here;}
    }
public:
    HostVector<FlatTransfer> transfers{HostFaultAllocator<FlatTransfer>("aca.transfers")};
    std::size_t ownedBytes=0,launches=0;int invalidCode=0;FlatAcaStats stats;
    std::array<unsigned long long,2> pairCounts{};
    static constexpr std::size_t batchScratchBytes=std::size_t(256)<<20;
    FlatAcaOracle(const FlatBlock& b,const FlatAcaOptions& o,FlatAcaPartition shared={}):block(b),options(o){
        if(options.expansionOrder&&block.hostTypes.empty())throw std::invalid_argument("The kernel expansion of the charge Gram belongs to mixed meshes");
        if(options.expansionOrder&&!block.images.empty())throw std::invalid_argument("The kernel expansion of the charge Gram has no image route: it reads the direct term only");
        block.validate(); options.validate();
        partition=shared.blocks.empty()?flatAcaPartition(block,options):std::move(shared);
        stats.elements=partition.elements;stats.clusters=partition.clusters;
        resourceFaultPoint("aca.stream.create");check(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));resourceAcquired();
    }
    FlatAcaOracle(const FlatAcaOracle&)=delete;FlatAcaOracle& operator=(const FlatAcaOracle&)=delete;
    ~FlatAcaOracle(){if(stream){cudaStreamSynchronize(stream);resourceReleased(cudaStreamDestroy(stream)==cudaSuccess);}}
    const HostVector<std::size_t>& permutation()const{return partition.permutation;}
    void compress(bool onlyNear=false){
        if(compressed)throw std::runtime_error("ACA oracle already compressed");
        // Prepared charges, sigma, the permutation and the active counter stay live through compression.
        const auto n=block.charges();std::size_t live=flatSum(FlatPrepared::workspaceBytes(block),checkedProduct(n,2*sizeof(double))+2*sizeof(int));
        flatReserve(live,"Flat ACA GPU reserve would be exceeded");
        prepared.prepare(block,stream,transfers,launches,invalidCode,false);
        sigma.allocate(n);const FlatDevice device=prepared.device();
        if(prepared.hex)fillSigmaHosts(device);
        else{acaSigma<<<unsigned((n+127)/128),128,0,stream>>>(device,sigma.data,prepared.invalid.data);check(cudaGetLastError());++launches;}
        if((invalidCode=prepared.flag(stream,transfers,"energy_flag"))!=0)throw std::runtime_error("Flat device Gram produced a nonfinite or nonpositive self-energy");
        if(!prepared.hex){uploadHosts(live);splitLargeLeaves();}
        rankOf.assign(partition.blocks.size(),0);
        HostVector<std::size_t> admissible{HostFaultAllocator<std::size_t>("aca.admissible")};
        for(std::size_t b=0;b<partition.blocks.size();++b)if(partition.blocks[b].admissible)admissible.push_back(b);
        stats.admissibleBlocks=admissible.size();
        if(onlyNear){
            if(!prepared.hex||!block.hostTypes.empty()||!block.images.empty()||options.expansionOrder)
                throw std::invalid_argument("The near-only Gram requires a direct pure HEX geometry");
            nearOnly=true;
            for(const auto& leaf:partition.blocks)if(!leaf.admissible){
                ++stats.denseLeaves;
                stats.denseCoefficients=flatSum(stats.denseCoefficients,checkedProduct(leaf.rows,leaf.columns));
            }
            stats.structuredHexReuse=prepared.hexPrepared.structuredReuse;
            stats.hexReusedDirections=prepared.hexPrepared.reusedDirections;
            ownedBytes=live;activeBytes=live;compressed=true;
            return;
        }
        const auto maxRank=options.maxRank;std::size_t peakScratch=0;const auto acaStarted=std::chrono::steady_clock::now();
        active.allocate(2);
        if(options.expansionOrder){if(!admissible.empty())compressExpansion(admissible,live,peakScratch);}
        else{
        Buffer<std::size_t> perm;perm.upload(partition.permutation);
        transfers.push_back({"aca_permutation","H2D",checkedProduct(n,sizeof(std::size_t))});
        const std::size_t hostStride=prepared.hex&&!admissible.empty()?hostRowWork():0;
        if(hostStride)uploadHosts(live);
        const bool directHost=prepared.hex&&block.hostTypes.empty()&&block.images.empty();
        // The ACA row kernel assumes whole hosts in native mode order. The
        // shared HACApK plan may slice or reorder those modes. Use the native
        // per-entry evaluator for those leaves without changing their owner.
        HostVector<unsigned char> safeRun(hostStarts.size(),0);
        HostVector<int> nativeFirst,nativeCount,nativeHost;
        int nativeOrder=0;
        if(hostStride)HexPrepared::layout(block,nativeFirst,nativeCount,nativeHost,nativeOrder);
        if(hostStride)for(std::size_t run=0;run<hostStarts.size();++run){
            const auto& h=hostStarts[run];
            bool valid=h.count==nativeCount[h.host];
            for(int k=0;k<h.count&&valid;++k)
                valid=partition.permutation[h.start+k]==std::size_t(nativeFirst[h.host]+k);
            safeRun[run]=valid;
        }
        auto complete=[&](std::size_t start,std::size_t count){
            if(!hostStride)return false;
            const auto begin=hostAt[start],end=hostAt[start+count-1]+1;
            return hostStarts[begin].start==start &&
                hostStarts[end-1].start+hostStarts[end-1].count==start+count &&
                std::all_of(safeRun.begin()+begin,safeRun.begin()+end,[](unsigned char v){return v!=0;});
        };
        auto batchHost=[&](std::size_t index){
            const auto& b=partition.blocks[index];
            return complete(b.row,b.rows)&&complete(b.column,b.columns);
        };
        for(std::size_t first=0;first<admissible.size();){
            // Bounded batch: U, V, residual row and used flags per leaf.
            HostVector<AcaLeafState> states{HostFaultAllocator<AcaLeafState>("aca.states")};std::size_t scratch=0;
            const bool useHosts=batchHost(admissible[first]);
            HostVector<AcaPairSpan> tiles{HostFaultAllocator<AcaPairSpan>("aca.tile-spans")};
            const auto hostWork=useHosts?checkedProduct(hostStride,acaHostWarps):0;
            for(;first<admissible.size()&&batchHost(admissible[first])==useHosts;++first){const auto& b=partition.blocks[admissible[first]];
                // The rank of a leaf cannot pass its smaller side.
                const auto leafRank=std::min({maxRank,b.rows,b.columns});
                const auto factorNeed=checkedProduct(b.rows+b.columns,leafRank)+b.columns+b.rows;
                const auto tileEntries=!useHosts&&b.columns&&b.rows<=(prepared.hex?65536:maxTileEntries)/b.columns?b.rows*b.columns:0;
                const auto need=factorNeed+hostWork+tileEntries;
                if(!states.empty()&&checkedProduct(scratch+need,sizeof(double))>batchScratchBytes)break;
                AcaLeafState s{b.row,b.column,b.rows,b.columns,scratch,scratch+b.rows*leafRank,scratch+(b.rows+b.columns)*leafRank,
                    scratch+(b.rows+b.columns)*leafRank+b.columns,0.,0.,0,acaActive,0,0,int(maxRank),0};
                if(hostWork){const auto rowHost=hostAt[b.row],columnHost=hostAt[b.column];
                    if(hostStarts[rowHost].start!=b.row||hostStarts[columnHost].start!=b.column)throw std::invalid_argument("ACA leaf does not start at a host");
                    s.rowHost=int(rowHost);s.rowHosts=int(hostAt[b.row+b.rows]-rowHost);s.columnHost=int(columnHost);s.columnHosts=int(hostAt[b.column+b.columns]-columnHost);
                    s.hostWork=scratch+need-hostWork;}
                if(tileEntries)s.gramTile=scratch+factorNeed;
                if(tileEntries&&!prepared.hex){s.gramTileReady=true;tiles.push_back({b.row,b.column,b.rows,b.columns,s.gramTile,0,0,0,0});}
                states.push_back(s);scratch+=need;}
            const auto batchBytes=checkedProduct(scratch,sizeof(double))+checkedProduct(states.size(),sizeof(AcaLeafState)+2*sizeof(int));
            flatReserve(batchBytes,"Flat ACA batch scratch would exceed the GPU reserve");peakScratch=std::max(peakScratch,batchBytes);
            Buffer<double> work;work.allocate(scratch);
            const bool cleared=!tiles.empty();
            if(cleared){check(cudaMemsetAsync(work.data,0,scratch*sizeof(double),stream));peakScratch=std::max(peakScratch,flatSum(batchBytes,fillFlatPairs(tiles,perm.data,work.data,stream)));}
            HostVector<int> ranks;
            if(useHosts&&directHost){
                stats.hexAcaSpecializedLeaves+=states.size();
                ranks=runLeaves(AcaHostEntry<true>{prepared.hexPrepared.d,perm.data,sigma.data,deviceHosts.data,hostStride},states,options.eps,work,scratch);
            }else if(useHosts)
                ranks=runLeaves(AcaHostEntry<false>{prepared.hexPrepared.d,perm.data,sigma.data,deviceHosts.data,hostStride},states,options.eps,work,scratch);
            else
                ranks=runLeaves(AcaGramEntry{device,perm.data,sigma.data},states,options.eps,work,scratch,cleared);
            const auto firstLeaf=first-states.size();std::size_t chunkCount=0;
            HostVector<Kept> batchKept{HostFaultAllocator<Kept>("aca.batch-kept")};
            for(std::size_t s=0;s<states.size();++s)keepFactors(ranks[2*s],ranks[2*s+1],admissible[firstLeaf+s],s,chunkCount,batchKept);
            moveFactors(states,batchKept,work,chunkCount,live);
            ++stats.batches;
        }
        }
        stats.acaMicroseconds=std::size_t(std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-acaStarted).count())-stats.momentMicroseconds;
        if(prepared.hex){const auto& h=prepared.hexPrepared;
            stats.structuredHexReuse=h.structuredReuse;stats.hexReusedDirections=h.reusedDirections;
            stats.farPairs=h.classItems[1];stats.midPairs=h.classItems[2]+h.classItems[3];stats.gradedPairs=h.classItems[4]+h.classItems[5];
            stats.farMicroseconds=h.classMicroseconds[1];stats.midMicroseconds=h.classMicroseconds[2]+h.classMicroseconds[3];stats.gradedMicroseconds=h.classMicroseconds[4]+h.classMicroseconds[5];}
        if(statesBytes)transfers.push_back({"aca_leaf_spans","H2D",statesBytes});
        if(reportBytes)transfers.push_back({"aca_leaf_status","D2H",reportBytes});
        if(activeCount)transfers.push_back({"aca_active_count","D2H",activeCount});
        if(packBytes)transfers.push_back({"aca_factor_pack_spans","H2D",packBytes});
        for(const auto& k:kept){stats.rankSum+=k.rank;stats.maxRank=std::max(stats.maxRank,k.rank);
            const auto& b=partition.blocks[k.block];stats.factorCoefficients+=k.rank*(b.rows+b.columns);}
        stats.lowrankLeaves=kept.size();stats.denseLeaves=partition.blocks.size()-kept.size();
        for(std::size_t b=0;b<partition.blocks.size();++b)if(!rankOf[b])stats.denseCoefficients+=partition.blocks[b].rows*partition.blocks[b].columns;
        ownedBytes=flatSum(live,flatSum(peakScratch,peakPackBytes));activeBytes=live;compressed=true;
    }
    template<class LeafType>HostVector<LeafType> leaves()const{
        if(!compressed)throw std::runtime_error("ACA oracle is not compressed");
        HostVector<LeafType> result;result.reserve(partition.blocks.size());
        for(std::size_t b=0;b<partition.blocks.size();++b){const auto& s=partition.blocks[b];
            if(nearOnly&&s.admissible)continue;
            LeafType leaf{};leaf.row=s.row;leaf.column=s.column;leaf.rows=s.rows;leaf.columns=s.columns;leaf.rank=rankOf[b];leaf.deferred=true;
            result.push_back(std::move(leaf));}
        return result;
    }
    // Keep the two factor slices at their original addresses. Only dense
    // entries need space in the resident FP64 buffer. Directions for both
    // halves of a symmetric leaf share its compact offset.
    void borrowFactors(Plan& p){
        if(kept.empty())return;
        if(!compressed || kept.size()!=p.deferredLowrank.size() || !p.uploads.empty())
            throw std::invalid_argument("Invalid ACA factor plan");
        std::size_t dense=0, leaf=0, offset=0;
        for(auto& d:p.directions)if(!d.rank){
            if(!d.transpose){
                auto& span=p.deferredDense.at(leaf++);
                if(span.offset!=d.a)throw std::invalid_argument("Dense ACA leaf order mismatch");
                span.offset=offset=dense;
                dense=flatSum(dense,checkedProduct(span.rows,span.columns));
            }
            d.a=offset;
        }
        if(leaf!=p.deferredDense.size() || flatSum(dense,stats.factorCoefficients)!=p.coefficientCount)
            throw std::invalid_argument("Invalid ACA coefficient count");
        p.coefficientCount=dense;
        for(const auto& k:kept){
            const auto& chunk=*chunks.at(k.chunk);
            const auto& b=partition.blocks[k.block];
            if(flatSum(k.u,checkedProduct(b.rows,k.rank))!=k.v ||
               flatSum(k.v,checkedProduct(b.columns,k.rank))>chunk.size)
                throw std::invalid_argument("Invalid ACA factor slices");
            p.sources.push_back({chunk.data,k.chunk,k.v,k.u});
        }
    }
    void convertFactors(Resident& resident){resident.convertFactors(chunks);launches+=chunks.size();}
    void fillDense(const Plan& p,double* coefficients,const std::size_t* devicePermutation,double* scale,cudaStream_t residentStream){
        if(!compressed)throw std::runtime_error("ACA oracle is not compressed");
        const auto n=block.charges();
        if(p.n!=n||p.permutation.size()!=n||p.deferredLowrank.size()!=kept.size()||p.deferredDense.size()+kept.size()!=(nearOnly?stats.denseLeaves:partition.blocks.size())||!p.uploads.empty())
            throw std::invalid_argument("ACA plan does not match its compressed partition");
        for(std::size_t i=0;i<n;++i)if(p.permutation[i]!=partition.permutation[i])throw std::invalid_argument("ACA plan permutation mismatch");
        // Plan spans follow leaf order; kept leaves are in admissible-block order.
        for(std::size_t k=0;k<kept.size();++k){const auto& span=p.deferredLowrank[k];const auto& b=partition.blocks[kept[k].block];
            if(span.row!=b.row||span.column!=b.column||span.rows!=b.rows||span.columns!=b.columns||span.rank!=kept[k].rank)
                throw std::invalid_argument("ACA low-rank span mismatch");
            if(!p.sources.empty())continue; // validated above, no second FP64 copy
            const auto* chunk=chunks[kept[k].chunk]->data;
            // HACApK layout: a1 = V (columns x rank), a2 = U (rows x rank), column-major.
            check(cudaMemcpyAsync(coefficients+span.a,chunk+kept[k].v,span.columns*span.rank*sizeof(double),cudaMemcpyDeviceToDevice,residentStream));
            check(cudaMemcpyAsync(coefficients+span.b,chunk+kept[k].u,span.rows*span.rank*sizeof(double),cudaMemcpyDeviceToDevice,residentStream));
        }
        const auto denseStarted=std::chrono::steady_clock::now();
        if(!p.deferredDense.empty()){
            if(prepared.hex)fillDenseHosts(p,coefficients,devicePermutation,residentStream);else fillDenseFlat(p,coefficients,devicePermutation,residentStream);
            if((invalidCode=prepared.flag(residentStream,transfers,"dense_flag"))!=0)throw std::runtime_error("Flat ACA dense leaf produced a nonfinite entry");
        }
        check(cudaMemcpyAsync(scale,sigma.data,n*sizeof(double),cudaMemcpyDeviceToDevice,residentStream));
        check(cudaStreamSynchronize(residentStream));
        if(pairSpanBytes)transfers.push_back({"aca_dense_pair_spans","H2D",pairSpanBytes});
        if(pairCountBytes)transfers.push_back({"aca_pair_queue_counts","D2H",pairCountBytes});
        prepared.readPairCounts(residentStream,transfers,pairCounts);
        stats.denseMicroseconds=std::size_t(std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-denseStarted).count());
    }
};
} // namespace radia_hmatrix_cuda
