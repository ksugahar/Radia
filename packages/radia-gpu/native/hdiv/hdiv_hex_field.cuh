// Device magnetization field of a resident HEX solution, with its mirror and cyclic images: the CPU direct route
// (HDivFieldEvaluator). All affine hosts take the exact 6-tet and 2-triangle polynomial fields of their physical
// charge densities; otherwise every host takes the shared tensor point cloud. E_T(x) = T E(T^-1 x), added with the
// image sign. Only probes, the state vector and geometry cross H2D and the requested field D2H; the charges are the
// resident charge map's product on the device.
#pragma once
#include "hdiv_flat_gram.cuh"
namespace radia_hmatrix_cuda {
constexpr int hexFieldThreads=64;
inline std::size_t fieldLaunchRows(std::size_t rowCount){
    int device=0,watchdog=0;
    check(cudaGetDevice(&device));
    check(cudaDeviceGetAttribute(&watchdog,cudaDevAttrKernelExecTimeout,device));
    // Preserve the previous grid cap on watchdog devices.
    return watchdog?std::min(rowCount,std::size_t(64)):rowCount;
}
// CPU GaussLegendreTable of the far field rules; the unused row zero and columns stay zero.
inline rad_hdiv_cuda::GaussLegendreTable makeHexFieldFarGauss(){
    rad_hdiv_cuda::GaussLegendreTable table{};
    for(int n=1;n<=rad_hdiv_cuda::FAR_MAX_NODES;++n)for(int i=0;i<n;++i){
        double t=std::cos(3.14159265358979323846*(i+0.75)/(n+0.5)),derivative=1.0;
        for(int iteration=0;iteration<100;++iteration){double p0=1.0,p1=t;
            for(int k=2;k<=n;++k){const double p2=((2.0*k-1.0)*t*p1-(k-1.0)*p0)/k;p0=p1;p1=p2;}
            derivative=n*(t*p1-p0)/(t*t-1.0);const double step=p1/derivative;t-=step;if(std::fabs(step)<1e-16)break;}
        table.x[n][i]=0.5*(1.0-t);table.w[n][i]=1.0/((1.0-t*t)*derivative*derivative);}
    return table;
}
inline void uploadHexFieldFarGauss(){
    const auto table=makeHexFieldFarGauss();
    check(cudaMemcpyToSymbol(rad_hdiv_cuda::DeviceFarGauss,&table,sizeof(table)));
}
// Physical density of one affine host about its centre, the CPU per-host polynomial.
__global__ void hexFieldPolynomials(HexDevice d,const double* charges,double* poly,int* invalid){
    const int g=int(blockIdx.x)*blockDim.x+threadIdx.x;if(g>=d.hosts)return;
    const bool cell=hexCell(d,g);const int ncoeff=cell?84:35;double lin[3][4],scaleInv=0.0,centre[3];double* out=poly+std::size_t(g)*84;
    if(!hexAffineForms(hexNodes(d,g),cell,lin,scaleInv)){atomicExch(invalid,1);return;}
    hexCenterForms(hexNodes(d,g),cell,lin,centre);
    for(int i=0;i<ncoeff;++i)out[i]=0.0;
    for(int l=0;l<d.count[g];++l){double mode[84];
        if(!hexMonomialCoeff(lin,scaleInv,cell,hexExponent(d,g,l),mode)){atomicExch(invalid,1);return;}
        const double q=charges[d.first[g]+l];for(int i=0;i<ncoeff;++i)out[i]+=q*mode[i];}
}
__device__ inline bool sameFieldVertex(const double* a,const double* b) {
    return a[0]==b[0] && a[1]==b[1] && a[2]==b[2];
}

// This scan runs only on a boundary hit. The three samples determine the
// quadratic trace and its Bernstein controls, as in the CPU evaluator.
template<class Surfaces>
__device__ inline bool fieldBoundaryCancels(const Surfaces& surfaces,
    std::size_t source,const double* r,
    unsigned edges,const double* normal) {
    using namespace rad_hdiv_cuda;
    constexpr double tolerance=0x1p-47;
    double scale=0;
    for (std::size_t g=0; g<surfaces.count; ++g) {
        double v[9];
        surfaces.vertices(g,v);
        for (int e=0; e<3; ++e) {
            const double* a=v+3*e;
            const double* b=v+3*((e+1)%3);
            double middle[3];
            for (int k=0;k<3;++k) middle[k]=a[k]+0.5*(b[k]-a[k]);
            const double left=surfaces.charge(g,v,a), right=surfaces.charge(g,v,b);
            const double control=2*surfaces.charge(g,v,middle)-0.5*(left+right);
            scale=fmax(scale,fmax(fabs(left),fabs(control)));
        }
    }
    const double floor=tolerance*scale;
    double v[9];
    surfaces.vertices(source,v);
    for (int edge=0; edge<3; ++edge) {
        if (!(edges&(1u<<edge))) continue;
        const double* a=v+3*edge;
        const double* b=v+3*((edge+1)%3);
        double middle[3],side[3],inward[3];
        for (int k=0;k<3;++k) {
            side[k]=b[k]-a[k];
            middle[k]=a[k]+0.5*side[k];
        }
        const double* samples[]={a,middle,b};
        double trace[3];
        for (int i=0;i<3;++i) trace[i]=surfaces.charge(source,v,samples[i]);
        if (fabs(trace[0])<=floor && fabs(trace[1])<=floor && fabs(trace[2])<=floor) continue;
        v3cross(normal,side,inward);
        bool matched=false;
        for (std::size_t g=0; g<surfaces.count; ++g) {
            if (g==source) continue;
            double neighbor[9];
            surfaces.vertices(g,neighbor);
            for (int other=0;other<3;++other) {
                const double* c=neighbor+3*other;
                const double* e=neighbor+3*((other+1)%3);
                if (!(sameFieldVertex(a,c)&&sameFieldVertex(b,e))
                    && !(sameFieldVertex(a,e)&&sameFieldVertex(b,c))) continue;
                double vertices[3][3],point[3],otherNormal[3],opposite[3];
                for (int k=0;k<3;++k) {
                    const double center=surfaces.center(g,neighbor,k);
                    point[k]=r[k]-center;
                    opposite[k]=neighbor[3*((other+2)%3)+k]-a[k];
                    for (int i=0;i<3;++i) vertices[i][k]=neighbor[3*i+k]-center;
                }
                if (!(TriangleBoundaryEdges(vertices,point,otherNormal)&(1u<<other))) continue;
                double cross[3];
                v3cross(normal,otherNormal,cross);
                if (v3nrm(cross)>tolerance || v3dot(opposite,inward)>=0.0) continue;
                if (matched) return false;
                for (int i=0;i<3;++i)
                    if (fabs(trace[i]-surfaces.charge(g,neighbor,samples[i]))>floor)
                        return false;
                matched=true;
            }
        }
        if (!matched) return false;
    }
    return true;
}


struct HexFieldSurfaces {
    const HexDevice& device;
    const double* poly;
    std::size_t count;

    __device__ int host(std::size_t g) const {return device.cells+int(g/2);}
    __device__ void vertices(std::size_t g,double v[9]) const {
        const double* nodes=hexNodes(device,host(g));
        const int corners[2][3]={{0,2,8},{0,8,6}};
        for (int i=0;i<3;++i)
            for (int k=0;k<3;++k) v[3*i+k]=nodes[3*corners[g%2][i]+k];
    }
    __device__ double center(std::size_t g,const double*,int k) const {
        return device.affineCenter[3*std::size_t(host(g))+k];
    }
    __device__ double charge(std::size_t g,const double*,const double point[3]) const {
        const int face=host(g);
        const double* p=poly+84*std::size_t(face);
        const double* center=device.affineCenter+3*std::size_t(face);
        const double x=point[0]-center[0],y=point[1]-center[1],z=point[2]-center[2];
        return p[0]+p[1]*z+p[2]*y+p[3]*x+p[4]*z*z+p[5]*y*z+p[6]*y*y
            +p[7]*x*z+p[8]*x*y+p[9]*x*x;
    }
};

// CPU FromPolynomialTet (order 1: cubic and quadratic closed forms) and FromSexticQuarticPolynomialTet (order 2).
__device__ inline void hexFieldAffineHost(const HexDevice& d,int g,const double* poly,const double* r,double* out,int* invalid){
    const double* p=poly+std::size_t(g)*84;const bool cell=hexCell(d,g);const int ncoeff=cell?84:35;
    bool empty=true;for(int i=0;i<ncoeff&&empty;++i)empty=p[i]==0.0;if(empty)return;
    const double* nd=hexNodes(d,g);const double* c=d.affineCenter+3*std::size_t(g);const double lr[3]={r[0]-c[0],r[1]-c[1],r[2]-c[2]};
    if(cell){
        const int corner[8]={0,2,8,6,18,20,26,24},tets[6][4]={{0,1,2,6},{0,2,3,6},{0,3,7,6},{0,7,4,6},{0,4,5,6},{0,5,1,6}};
        for(int sub=0;sub<6;++sub){double V[4][3];for(int i=0;i<4;++i)for(int k=0;k<3;++k)V[i][k]=nd[3*corner[tets[sub][i]]+k]-c[k];
            if(d.order==1){double value[3]={0.0,0.0,0.0};rad_hdiv_cuda::TetVolFieldCubic(V,lr,p,value);for(int k=0;k<3;++k)out[k]+=value[k];}
            else{double basis[84][3];rad_hdiv_cuda::TetVolFieldBasisUpTo6(V,lr,basis);
                for(int i=0;i<84;++i)for(int k=0;k<3;++k)out[k]+=p[i]*basis[i][k];}}
        return;
    }
    const int corner[4]={0,2,8,6},tris[2][3]={{0,1,2},{0,2,3}};
    for(int sub=0;sub<2;++sub){double V[3][3];for(int i=0;i<3;++i)for(int k=0;k<3;++k)V[i][k]=nd[3*corner[tris[sub][i]]+k]-c[k];
        if(d.order==1){double slope[3],hessian[3][3],value[3]={0.0,0.0,0.0};
            for(int a=0;a<3;++a){int e[3]={0,0,0};e[a]=1;slope[a]=p[radia_hdiv_typed::HexPolyIdx(e[0],e[1],e[2])];}
            for(int a=0;a<3;++a)for(int b=0;b<3;++b){int e[3]={0,0,0};++e[a];++e[b];const double v=p[radia_hdiv_typed::HexPolyIdx(e[0],e[1],e[2])];hessian[a][b]=a==b?v:0.5*v;}
            double normal[3];
            const unsigned edges=rad_hdiv_cuda::TriangleBoundaryEdges(V,lr,normal);
            if (edges) {
                const HexFieldSurfaces surfaces{d,poly,2*std::size_t(d.hosts-d.cells)};
                const auto source=2*std::size_t(g-d.cells)+sub;
                if (!fieldBoundaryCancels(surfaces,source,r,edges,normal)) {
                    atomicOr(invalid,2);
                    return;
                }
                rad_hdiv_cuda::QuadTriFieldImpl(V,lr,p[0],slope,hessian,edges,value);
            } else {
                rad_hdiv_cuda::QuadTriField(V,lr,p[0],slope,hessian,value);
            }
            for(int k=0;k<3;++k)out[k]+=value[k];}
        else{double basis[35][3];rad_hdiv_cuda::TriFieldBasisUpTo4(V,lr,basis);
            for(int i=0;i<35;++i)for(int k=0;k<3;++k)out[k]+=p[i]*basis[i][k];}}
}
// CPU shared tensor cloud: co-located charge modes combine at each point, the rule the host far table holds.
__device__ inline void hexFieldCloudHost(const HexDevice& d,int g,const double* charges,const double* r,double* out){
    const int n1=d.out.n,np=hexCell(d,g)?n1*n1*n1:n1*n1;const double* X=d.farX+3*std::size_t(g)*d.farStride;const double* W=d.farW+std::size_t(g)*d.farStride;
    for(int q=0;q<np;++q){const double xi[3]={d.out.x[q%n1],d.out.x[(q/n1)%n1],hexCell(d,g)?d.out.x[q/(n1*n1)]:0.0};
        double density=0.0;for(int l=0;l<d.count[g];++l)density+=charges[d.first[g]+l]*hexDensity(d,g,hexExponent(d,g,l),xi);
        rad_hdiv::AddCloudPoint(X+3*q,W[q]*density,r,out);}
}
__device__ inline double hexFieldBlockSum(double x,double* shared){
    shared[threadIdx.x]=x;__syncthreads();
    for(int s=hexFieldThreads/2;s>0;s>>=1){if(int(threadIdx.x)<s)shared[threadIdx.x]+=shared[threadIdx.x+s];__syncthreads();}
    const double r=shared[0];__syncthreads();return r;
}
__global__ void hexFieldMoments(HexDevice d,const double* poly,rad_hdiv::FieldMultipole* hosts,int* invalid){
    const int g=int(blockIdx.x)*blockDim.x+threadIdx.x;
    if(g>=d.hosts)return;
    const bool cell=hexCell(d,g);
    const double* nodes=hexNodes(d,g);
    const double* center=d.affineCenter+3*std::size_t(g);
    const int corners[8]={0,2,8,6,18,20,26,24};
    auto& host=hosts[g];
    for(int axis=0;axis<3;++axis)host.center[axis]=center[axis];
    host.radius2=0;
    for(int i=0;i<(cell?8:4);++i)
        host.radius2=fmax(host.radius2,rad_hdiv::FieldSquaredDistance(nodes+3*corners[i],center));
    if(!(host.radius2>0&&isfinite(host.radius2))){atomicExch(invalid,1);return;}
    for(double& value : host.moments)value=0;
    const double* p=poly+84*std::size_t(g);
    if(cell){
        const int tets[6][4]={{0,1,2,6},{0,2,3,6},{0,3,7,6},{0,7,4,6},{0,4,5,6},{0,5,1,6}};
        for(int sub=0;sub<6;++sub){
            double v[4][3];
            for(int i=0;i<4;++i)for(int axis=0;axis<3;++axis)v[i][axis]=nodes[3*corners[tets[sub][i]]+axis];
            rad_hdiv::IntegrateFarHostSimplex(host,v,center,p,d.order==1?3:6);
        }
    }else{
        const int tris[2][3]={{0,1,2},{0,2,3}};
        for(int sub=0;sub<2;++sub){
            double v[3][3];
            for(int i=0;i<3;++i)for(int axis=0;axis<3;++axis)v[i][axis]=nodes[3*corners[tris[sub][i]]+axis];
            rad_hdiv::IntegrateFarHostSimplex(host,v,center,p,d.order==1?2:4);
        }
    }
    for(double value : host.moments)if(!isfinite(value))atomicExch(invalid,1);
}
// One block per (probe, term); its threads share the hosts, then reduce.
__global__ void hexFieldRows(HexDevice d,const double* charges,const double* poly,bool affine,const double* probes,std::size_t firstRow,double* rows,const rad_hdiv::FieldMultipole* moments,unsigned long long* farPairs,bool mixed,int* invalid){
    __shared__ double shared[hexFieldThreads];
    const auto row=firstRow+std::size_t(blockIdx.x);const std::size_t terms=1+std::size_t(d.imageCount),probe=row/terms;const int img=int(row%terms);
    double rm[3];hexImagePoint(d,img,probes+3*probe,rm);double sum[3]={0.0,0.0,0.0};
    double farCount=0;
    for(int g=int(threadIdx.x);g<d.hosts;g+=hexFieldThreads){
        if(moments&&(mixed?rad_hdiv::AddFarHostFieldMixed(moments[g],rm,sum):rad_hdiv::AddFarHostField(moments[g],rm,sum))){++farCount;continue;}
        if(affine)hexFieldAffineHost(d,g,poly,rm,sum,invalid);else hexFieldCloudHost(d,g,charges,rm,sum);}
    if(moments){farCount=hexFieldBlockSum(farCount,shared);if(threadIdx.x==0&&farCount>0)atomicAdd(farPairs,static_cast<unsigned long long>(farCount));}
    for(int k=0;k<3;++k)sum[k]=hexFieldBlockSum(sum[k],shared);
    if(threadIdx.x==0){double image[3];hexImageVector(d,img,sum,image);const double sign=img?d.images[img-1].sign:1.0;
        for(int k=0;k<3;++k)rows[3*row+k]=sign*image[k];}
}
// Scales by 1/(4 pi) like the CPU field_from_solution.
__global__ void hexFieldReduce(std::size_t probes,std::size_t terms,const double* rows,double* field,int* invalid){
    const auto p=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(p>=probes)return;
    for(int k=0;k<3;++k){double sum=0.0;for(std::size_t t=0;t<terms;++t)sum+=rows[3*(p*terms+t)+k];
        const double value=sum/(4.0*3.14159265358979323846);if(!isfinite(value))atomicOr(invalid,1);field[3*p+k]=value;}
}
struct HexFieldResult {HostVector<double> field;HostVector<FlatTransfer> transfers{HostFaultAllocator<FlatTransfer>("hex.field-transfers")};std::size_t launches=0,ownedBytes=0,farPairs=0,exactPairs=0;const char* fieldRule="";bool affine=false;const char* route="";};
// x is the prepared FE state; the Resident supplies q = B x on its own stream and device.
inline HexFieldResult hexDeviceField(const FlatBlock& block,Resident& resident,const HostVector<double>& x,const HostVector<double>& points,bool multipole,bool mixed){
    if(!block.hex||!block.hostTypes.empty())throw std::invalid_argument("Device field evaluation has no route for this geometry family");
    if(points.empty()||points.size()%3||x.size()!=resident.fieldStateSize())throw std::invalid_argument("Device field evaluation requires (points,3) probes and the prepared state");
    for(double v:points)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite field probe");
    for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite field state");
    const std::size_t probes=points.size()/3,terms=1+block.images.size(),rowCount=checkedProduct(probes,terms),n=block.charges();
    if(rowCount>std::size_t(INT_MAX))throw std::invalid_argument("Device field probes exceed the launch range");
    HexFieldResult result;cudaStream_t stream=resident.executionStream();
    auto record=[&](const char* payload,const char* direction,std::size_t bytes){result.transfers.push_back({payload,direction,bytes});};
    uploadHexFieldFarGauss();record("field_far_gauss","H2D",sizeof(rad_hdiv_cuda::GaussLegendreTable));
    HexPrepared prepared;int code=0;prepared.prepareHosts(block,stream,record,result.launches,code);
    const HexDevice d=prepared.d;const std::size_t hosts=block.cellCount()+block.faceCount();
    Buffer<double> state,charges,probe,poly,rows,field;
    state.upload(x);record("field_state","H2D",checkedProduct(x.size(),sizeof(double)));
    probe.upload(points);record("field_probes","H2D",checkedProduct(points.size(),sizeof(double)));
    charges.allocate(n);resident.chargeProducts(state.data,charges.data);
    // CPU route choice: one non-affine host sends every host to the cloud.
    {HostVector<unsigned char> flags(hosts,0,HostFaultAllocator<unsigned char>("hex.field-affine"));
        check(cudaMemcpyAsync(flags.data(),d.affine,hosts,cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));record("field_host_affine","D2H",hosts);
        result.affine=true;for(auto flag:flags)result.affine=result.affine&&flag!=0;}
    const bool expand = multipole && result.affine;
    if (mixed && !expand) throw std::invalid_argument("Mixed field precision requires affine HEX multipoles");
    result.route=result.affine?"device-hex-polynomial":"device-hex-cloud";
    poly.allocate(result.affine?checkedProduct(hosts,84):1);
    if(result.affine){hexFieldPolynomials<<<unsigned((hosts+127)/128),128,0,stream>>>(d,charges.data,poly.data,prepared.invalid.data);check(cudaGetLastError());++result.launches;
        if(prepared.flag(stream,record,"field_polynomial_flag")!=0)throw std::runtime_error("Device field polynomial is nonfinite or its host stopped being affine");}
    Buffer<rad_hdiv::FieldMultipole> moments;
    Buffer<unsigned long long> farPairs;
    if (expand) {
        moments.allocate(hosts);
        farPairs.allocate(1);
        check(cudaMemsetAsync(farPairs.data,0,sizeof(unsigned long long),stream));
        hexFieldMoments<<<unsigned((hosts+127)/128),128,0,stream>>>(d,poly.data,moments.data,prepared.invalid.data);
        check(cudaGetLastError());++result.launches;
        if (prepared.flag(stream,record,"field_multipole_flag")!=0) throw std::runtime_error("Invalid device field multipole");
    }
    result.farPairs=0;
    result.exactPairs=checkedProduct(rowCount,hosts);
    result.fieldRule=multipole?"multipole":"direct";
    rows.allocate(checkedProduct(rowCount,3));field.allocate(points.size());
    const std::size_t launchRows=fieldLaunchRows(rowCount);
    for(std::size_t first=0;first<rowCount;first+=launchRows){const auto here=std::min(launchRows,rowCount-first);
        hexFieldRows<<<unsigned(here),hexFieldThreads,0,stream>>>(d,charges.data,poly.data,result.affine,probe.data,first,rows.data,moments.data,farPairs.data,mixed,prepared.invalid.data);
        check(cudaGetLastError());++result.launches;}
    hexFieldReduce<<<unsigned((probes+63)/64),64,0,stream>>>(probes,terms,rows.data,field.data,prepared.invalid.data);check(cudaGetLastError());++result.launches;
    const int fieldFlag=prepared.flag(stream,record,"field_flag");
    if(fieldFlag&2)throw std::runtime_error("Device field evaluation: undefined charged edge or vertex field");
    if(fieldFlag&1)throw std::runtime_error("Device field evaluation produced a nonfinite value");
    result.field.resize(points.size());
    check(cudaMemcpyAsync(result.field.data(),field.data,points.size()*sizeof(double),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));
    record("field_values","D2H",points.size()*sizeof(double));
    result.ownedBytes=checkedProduct(rowCount,3*sizeof(double))+checkedProduct(n+x.size()+2*points.size(),sizeof(double))+(result.affine?checkedProduct(hosts,84*sizeof(double)):0);
    if (expand) {
        unsigned long long count=0;
        check(cudaMemcpyAsync(&count,farPairs.data,sizeof(count),cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));
        record("field_far_pairs","D2H",sizeof(count));
        if(count>result.exactPairs)throw std::runtime_error("Invalid device field pair count");
        result.farPairs=std::size_t(count);
        result.exactPairs-=result.farPairs;
    }
    if(expand)result.ownedBytes=flatSum(result.ownedBytes,flatSum(checkedProduct(hosts,sizeof(rad_hdiv::FieldMultipole)),sizeof(unsigned long long)));
    return result;
}
} // namespace radia_hmatrix_cuda
