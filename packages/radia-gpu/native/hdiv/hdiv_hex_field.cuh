// Device magnetization field of a resident HEX solution, with its mirror and cyclic images: the CPU direct route
// (HDivFieldEvaluator). All affine hosts take the exact 6-tet and 2-triangle polynomial fields of their physical
// charge densities; otherwise, on a mixed mesh and for the field gradient, every host takes the shared integration of
// rad_hdiv_mapped_field.h (hdiv_mapped_field.cuh). E_T(x) = T E(T^-1 x), added with the image sign. Only probes, the state vector and geometry cross H2D and the requested field D2H; the charges are the
// resident charge map's product on the device.
#pragma once
#include "hdiv_flat_gram.cuh"
#include "hdiv_field_tree.cuh"
#include "hdiv_mapped_field.cuh"
namespace radia_hmatrix_cuda {
constexpr int hexFieldThreads=64;
inline std::size_t fieldLaunchRows(std::size_t rowCount){
    int device=0,watchdog=0;
    check(cudaGetDevice(&device));
    check(cudaDeviceGetAttribute(&watchdog,cudaDevAttrKernelExecTimeout,device));
    // Preserve the previous grid cap on watchdog devices.
    return watchdog?std::min(rowCount,std::size_t(64)):rowCount;
}
// Gauss rule of n points on [0,1].
inline void fieldGauss01(int n,double* x,double* w){
    for(int i=0;i<n;++i){
        double t=std::cos(3.14159265358979323846*(i+0.75)/(n+0.5)),derivative=1.0;
        for(int iteration=0;iteration<100;++iteration){double p0=1.0,p1=t;
            for(int k=2;k<=n;++k){const double p2=((2.0*k-1.0)*t*p1-(k-1.0)*p0)/k;p0=p1;p1=p2;}
            derivative=n*(t*p1-p0)/(t*t-1.0);const double step=p1/derivative;t-=step;if(std::fabs(step)<1e-16)break;}
        x[i]=0.5*(1.0-t);w[i]=1.0/((1.0-t*t)*derivative*derivative);}
}
// CPU GaussLegendreTable of the far field rules; the unused row zero and columns stay zero.
inline rad_hdiv_cuda::GaussLegendreTable makeHexFieldFarGauss(){
    rad_hdiv_cuda::GaussLegendreTable table{};
    for(int n=1;n<=rad_hdiv_cuda::FAR_MAX_NODES;++n)fieldGauss01(n,table.x[n],table.w[n]);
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
template<class Surfaces>
__device__ inline bool fieldBoundaryCancels(const Surfaces& surfaces,
    std::size_t source,const double* r,unsigned edges,const double* normal) {
    return rad_hdiv_cuda::TriangleBoundaryCancels(
        surfaces,source,r,edges,normal,rad_hdiv_cuda::TriangleChargeFloor(surfaces));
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
        return rad_hdiv_cuda::PackedTrianglePolynomialCharge(p,center,point);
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
__device__ inline double hexFieldBlockSum(double x,double* shared){
    shared[threadIdx.x]=x;__syncthreads();
    for(int s=hexFieldThreads/2;s>0;s>>=1){if(int(threadIdx.x)<s)shared[threadIdx.x]+=shared[threadIdx.x+s];__syncthreads();}
    const double r=shared[0];__syncthreads();return r;
}
__global__ void hexFieldMoments(HexDevice d,const double* poly,rad_hdiv::FieldTreeNode* tree,const int* leaf,int* invalid){
    const int g=int(blockIdx.x)*blockDim.x+threadIdx.x;
    if(g>=d.hosts)return;
    const bool cell=hexCell(d,g);
    const double* nodes=hexNodes(d,g);
    const double* center=d.affineCenter+3*std::size_t(g);
    const int corners[8]={0,2,8,6,18,20,26,24};
    auto& host=fieldTreeLeaf(tree,leaf,g);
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
__global__ void hexFieldRows(HexDevice d,const double* poly,const double* probes,std::size_t firstRow,double* rows,FieldNear exact,int* invalid){
    __shared__ double shared[hexFieldThreads];
    const auto row=firstRow+std::size_t(blockIdx.x);const std::size_t terms=1+std::size_t(d.imageCount),probe=row/terms;const int img=int(row%terms);
    double rm[3];hexImagePoint(d,img,probes+3*probe,rm);double sum[3]={0.0,0.0,0.0};
    for(int k=int(threadIdx.x),count=exact.size(blockIdx.x,d.hosts);k<count;k+=hexFieldThreads)hexFieldAffineHost(d,exact.at(blockIdx.x,k),poly,rm,sum,invalid);
    for(int k=0;k<3;++k)sum[k]=hexFieldBlockSum(sum[k],shared);
    if(threadIdx.x==0){double image[3];exact.addFar(blockIdx.x,sum);hexImageVector(d,img,sum,image);const double sign=img?d.images[img-1].sign:1.0;
        for(int k=0;k<3;++k)rows[3*row+k]=sign*image[k];}
}
// Scales by 1/(4 pi) like the CPU field_from_solution.
__global__ void hexFieldReduce(std::size_t probes,std::size_t terms,const double* rows,double* field,int* invalid){
    const auto p=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(p>=probes)return;
    for(int k=0;k<3;++k){double sum=0.0;for(std::size_t t=0;t<terms;++t)sum+=rows[3*(p*terms+t)+k];
        const double value=sum/(4.0*3.14159265358979323846);if(!isfinite(value))atomicOr(invalid,1);field[3*p+k]=value;}
}
struct HexFieldResult {HostVector<double> field;HostVector<FlatTransfer> transfers{HostFaultAllocator<FlatTransfer>("hex.field-transfers")};std::size_t launches=0,ownedBytes=0,farPairs=0,exactPairs=0;const char* fieldRule="";bool affine=false;const char* route="";};
// Launches the exact kernel over the rows, after the tree when there is one.
template<class Record,class Launch>
inline void fieldRowPasses(FieldTreeStage* tree,std::size_t rowCount,std::size_t terms,const HexImage* images,const double* probes,bool mixed,
        cudaStream_t stream,Record& record,std::size_t& launches,Launch&& launch){
    const std::size_t cap=fieldLaunchRows(rowCount),pass=tree?FieldTreeStage::passFor(tree->hosts):rowCount;
    for(std::size_t begin=0;begin<rowCount;begin+=pass){const std::size_t rows=std::min(pass,rowCount-begin);
        FieldNear exact;if(tree)exact=tree->walk<3>(images,int(terms),probes,begin,rows,mixed,stream,record,launches);
        const std::size_t step=tree?std::max<std::size_t>(cap,1024):cap;   // few exact hosts are left per row
        for(std::size_t at=0;at<rows;at+=step){const std::size_t here=std::min(step,rows-at);
            FieldNear part=exact;if(tree){part.first+=at;part.expansion+=3*at;}
            launch(begin+at,here,part);check(cudaGetLastError());++launches;}
        if(tree)check(cudaStreamSynchronize(stream));   // the lists are reused
    }
}
// x is the prepared FE state; the Resident supplies q = B x on its own stream and device.
inline HexFieldResult hexDeviceField(const FlatBlock& block,Resident& resident,const HostVector<double>& x,const HostVector<double>& points,bool multipole,bool mixed,bool gradient){
    if(!block.hex)throw std::invalid_argument("Device field evaluation has no route for this geometry family");
    if(points.empty()||points.size()%3||x.size()!=resident.fieldStateSize())throw std::invalid_argument("Device field evaluation requires (points,3) probes and the prepared state");
    for(double v:points)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite field probe");
    for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite field state");
    const std::size_t probes=points.size()/3,terms=1+block.images.size(),rowCount=checkedProduct(probes,terms),n=block.charges();
    if(rowCount>std::size_t(INT_MAX))throw std::invalid_argument("Device field probes exceed the launch range");
    HexFieldResult result;cudaStream_t stream=resident.executionStream();
    auto record=[&](const char* payload,const char* direction,std::size_t bytes){result.transfers.push_back({payload,direction,bytes});};
    HexPrepared prepared;int code=0;prepared.prepareHosts(block,stream,record,result.launches,code);
    const HexDevice d=prepared.d;const std::size_t hosts=block.cellCount()+block.faceCount();
    Buffer<double> state,charges,probe,poly,rows,field;
    state.upload(x);record("field_state","H2D",checkedProduct(x.size(),sizeof(double)));
    probe.upload(points);record("field_probes","H2D",checkedProduct(points.size(),sizeof(double)));
    charges.allocate(n);resident.chargeProducts(state.data,charges.data);
    // CPU route choice: one non-affine host sends every host to the shared integration, as do a mixed mesh and the gradient.
    if(!gradient&&block.hostTypes.empty()){HostVector<unsigned char> flags(hosts,0,HostFaultAllocator<unsigned char>("hex.field-affine"));
        check(cudaMemcpyAsync(flags.data(),d.affine,hosts,cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));record("field_host_affine","D2H",hosts);
        result.affine=true;for(auto flag:flags)result.affine=result.affine&&flag!=0;}
    if(mixed&&(!multipole||gradient))throw std::invalid_argument("Mixed field precision requires multipole evaluation");
    if(!result.affine){
        const auto evaluated=gradient?mappedDeviceField<6>(block,d,charges.data,probe.data,probes,true,false,stream,record,result.launches)
                                     :mappedDeviceField<3>(block,d,charges.data,probe.data,probes,multipole,mixed,stream,record,result.launches);
        result.field=evaluated.values;result.farPairs=evaluated.farPairs;result.exactPairs=checkedProduct(rowCount,hosts)-evaluated.farPairs;result.fieldRule=multipole||gradient?"multipole":"direct";
        result.route=block.hostTypes.empty()?"device-hex-mapped":"device-mixed-mapped";
        result.ownedBytes=flatSum(evaluated.ownedBytes,checkedProduct(n+x.size()+points.size(),sizeof(double)));
        return result;
    }
    uploadHexFieldFarGauss();record("field_far_gauss","H2D",sizeof(rad_hdiv_cuda::GaussLegendreTable));
    const bool expand=multipole;
    result.route="device-hex-polynomial";
    poly.allocate(checkedProduct(hosts,84));
    hexFieldPolynomials<<<unsigned((hosts+127)/128),128,0,stream>>>(d,charges.data,poly.data,prepared.invalid.data);check(cudaGetLastError());++result.launches;
    if(prepared.flag(stream,record,"field_polynomial_flag")!=0)throw std::runtime_error("Device field polynomial is nonfinite or its host stopped being affine");
    FieldTreeStage tree;
    if (expand) {
        const std::size_t cells=block.cellCount();std::vector<rad_hdiv::FieldMultipole> balls(hosts);
        const int corners[8]={0,2,8,6,18,20,26,24};
        for(std::size_t g=0;g<hosts;++g){const bool cell=g<cells;const double* nodes=cell?block.cells.data()+81*g:block.faces.data()+27*(g-cells);
            rad_hdiv::FieldVertexBall(balls[g],cell?8:4,[&](int i){return nodes+3*corners[i];});}
        tree.prepare(balls,record);
        hexFieldMoments<<<unsigned((hosts+127)/128),128,0,stream>>>(d,poly.data,tree.nodes.data,tree.leaf.data,prepared.invalid.data);
        check(cudaGetLastError());++result.launches;
        tree.sum(prepared.invalid.data,stream,result.launches);
        if (prepared.flag(stream,record,"field_multipole_flag")!=0) throw std::runtime_error("Invalid device field multipole");
    }
    result.farPairs=0;
    result.exactPairs=checkedProduct(rowCount,hosts);
    result.fieldRule=expand?"multipole":"direct";
    rows.allocate(checkedProduct(rowCount,3));field.allocate(points.size());
    fieldRowPasses(expand?&tree:nullptr,rowCount,terms,d.images,probe.data,mixed,stream,record,result.launches,[&](std::size_t firstRow,std::size_t here,const FieldNear& exact){
        hexFieldRows<<<unsigned(here),hexFieldThreads,0,stream>>>(d,poly.data,probe.data,firstRow,rows.data,exact,prepared.invalid.data);});
    hexFieldReduce<<<unsigned((probes+63)/64),64,0,stream>>>(probes,terms,rows.data,field.data,prepared.invalid.data);check(cudaGetLastError());++result.launches;
    const int fieldFlag=prepared.flag(stream,record,"field_flag");
    if(fieldFlag&2)throw std::runtime_error("Device field evaluation: undefined charged edge or vertex field");
    if(fieldFlag&1)throw std::runtime_error("Device field evaluation produced a nonfinite value");
    result.field.resize(points.size());
    check(cudaMemcpyAsync(result.field.data(),field.data,points.size()*sizeof(double),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));
    record("field_values","D2H",points.size()*sizeof(double));
    result.ownedBytes=checkedProduct(rowCount,3*sizeof(double))+checkedProduct(n+x.size()+2*points.size(),sizeof(double))+checkedProduct(hosts,84*sizeof(double));
    if(expand){tree.close(record);result.farPairs=tree.farPairs;result.exactPairs=tree.nearPairs;result.ownedBytes=flatSum(result.ownedBytes,tree.ownedBytes());}
    return result;
}
} // namespace radia_hmatrix_cuda
