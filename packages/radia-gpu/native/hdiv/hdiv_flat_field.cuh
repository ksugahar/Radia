// Device magnetization field of a resident TET solution, with its mirror and cyclic images: the CPU direct route
// (HDivFieldEvaluator). Affine hosts take the closed-form cell and triangle fields of their physical polynomials about the
// host centroid; curved hosts integrate their P2 maps with the Gram's Duffy rule at every probe. E_T(x) = T E(T^-1 x),
// added with the image sign. Only probes, the state vector, geometry and host lists cross H2D and the requested field D2H;
// the charges are the resident charge map's product on the device.
#pragma once
#include "hdiv_hex_field.cuh"
namespace radia_hmatrix_cuda {
// One row per host: affine polynomials in graded monomial order, or curved reference modes.
constexpr std::size_t flatFieldStride=20;
__device__ inline int flatCurvedCellMode(const int* e){return e[0]?1:e[1]?2:e[2]?3:0;}
__device__ inline int flatCurvedFaceMode(const int* e){
    if(e[0]==0)return e[1];
    return e[0]==1?3+e[1]:5;
}
__global__ void flatFieldPolynomials(FlatDevice d,std::size_t cellCount,std::size_t hosts,const std::size_t* first,const int* order,const double* charges,double* poly,int* invalid){
    const auto g=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(g>=hosts)return;
    const bool cell=g<cellCount;double* out=poly+g*flatFieldStride;
    for(std::size_t i=0;i<flatFieldStride;++i)out[i]=0.0;
    for(std::size_t k=first[g];k<first[g+1];++k){const int a=order[k];const double q=charges[a];const FlatCharge& c=d.charges[a];
        if(d.curved)out[cell?flatCurvedCellMode(c.expo):flatCurvedFaceMode(c.expo)]+=q;
        else if(cell){out[hexPolyIdx(0,0,0)]+=q*c.a;out[hexPolyIdx(1,0,0)]+=q*c.b[0];out[hexPolyIdx(0,1,0)]+=q*c.b[1];out[hexPolyIdx(0,0,1)]+=q*c.b[2];}
        else{out[0]+=q*c.a;for(int i=0;i<3;++i)out[1+i]+=q*c.b[i];for(int i=0;i<9;++i)out[4+i]+=q*c.c[i];}}
    if(!d.curved&&!cell){
        double quadratic[10]={};
        rad_hdiv::FieldQuadraticPolynomial(out[0],out+1,out+4,quadratic);
        for(int i=0;i<10;++i)out[i]=quadratic[i];
        for(std::size_t i=10;i<flatFieldStride;++i)out[i]=0.0;
    }
    for(std::size_t i=0;i<flatFieldStride;++i)if(!isfinite(out[i]))atomicExch(invalid,1);
}

__device__ inline double flatSurfaceCharge(const double* v, const double* p, const double* point) {
    double x[3];
    for (int k=0; k<3; ++k)
        x[k]=point[k]-(v[k]+v[3+k]+v[6+k])/3.0;
    return p[0]+p[1]*x[2]+p[2]*x[1]+p[3]*x[0]
        +p[4]*x[2]*x[2]+p[5]*x[1]*x[2]+p[6]*x[1]*x[1]
        +p[7]*x[0]*x[2]+p[8]*x[0]*x[1]+p[9]*x[0]*x[0];
}

__device__ inline bool flatSameVertex(const double* a,const double* b) {
    return a[0]==b[0] && a[1]==b[1] && a[2]==b[2];
}

// This scan runs only on a boundary hit. The three samples determine the
// quadratic trace and its Bernstein controls, as in the CPU evaluator.
__device__ inline bool flatBoundaryCancels(const FlatDevice& d,std::size_t cellCount,
    std::size_t hosts,std::size_t source,const double* poly,const double* r,
    unsigned edges,const double* normal) {
    using namespace rad_hdiv_cuda;
    constexpr double tolerance=0x1p-47;
    double scale=0;
    for (std::size_t g=cellCount; g<hosts; ++g) {
        const double* v=d.faceNodes+9*(g-cellCount);
        const double* p=poly+g*flatFieldStride;
        for (int e=0; e<3; ++e) {
            const double* a=v+3*e;
            const double* b=v+3*((e+1)%3);
            double middle[3];
            for (int k=0;k<3;++k) middle[k]=a[k]+0.5*(b[k]-a[k]);
            const double left=flatSurfaceCharge(v,p,a), right=flatSurfaceCharge(v,p,b);
            const double control=2*flatSurfaceCharge(v,p,middle)-0.5*(left+right);
            scale=fmax(scale,fmax(fabs(left),fabs(control)));
        }
    }
    const double floor=tolerance*scale;
    const double* v=d.faceNodes+9*(source-cellCount);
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
        for (int i=0;i<3;++i) trace[i]=flatSurfaceCharge(v,poly+source*flatFieldStride,samples[i]);
        if (fabs(trace[0])<=floor && fabs(trace[1])<=floor && fabs(trace[2])<=floor) continue;
        v3cross(normal,side,inward);
        bool matched=false;
        for (std::size_t g=cellCount; g<hosts; ++g) {
            if (g==source) continue;
            const double* neighbor=d.faceNodes+9*(g-cellCount);
            for (int other=0;other<3;++other) {
                const double* c=neighbor+3*other;
                const double* e=neighbor+3*((other+1)%3);
                if (!(flatSameVertex(a,c)&&flatSameVertex(b,e))
                    && !(flatSameVertex(a,e)&&flatSameVertex(b,c))) continue;
                double vertices[3][3],point[3],otherNormal[3],opposite[3];
                for (int k=0;k<3;++k) {
                    const double center=(neighbor[k]+neighbor[3+k]+neighbor[6+k])/3.0;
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
                    if (fabs(trace[i]-flatSurfaceCharge(neighbor,poly+g*flatFieldStride,samples[i]))>floor)
                        return false;
                matched=true;
            }
        }
        if (!matched) return false;
    }
    return true;
}


// Translate and rotate the quadratic surface density in FP64. The frame
// keeps the plane height and nearest-edge separation before narrowing.
__device__ inline void flatTriangleField32(const double V[3][3], const double r[3],
    const double* p, unsigned edges, double value[3]) {
    using namespace rad_hdiv_cuda;
    int edge=0;
    double best=1e300;
    for(int i=0;i<3;++i) {
        double side[3],offset[3];
        for(int k=0;k<3;++k) {side[k]=V[(i+1)%3][k]-V[i][k];offset[k]=r[k]-V[i][k];}
        const double length2=v3dot(side,side);
        if(length2==0.0) continue;
        const double t=fmin(1.0,fmax(0.0,v3dot(side,offset)/length2));
        for(int k=0;k<3;++k) offset[k]-=t*side[k];
        const double distance=v3dot(offset,offset);
        if(distance<best){best=distance;edge=i;}
    }
    const double* a=V[edge];
    const double* b=V[(edge+1)%3];
    const double* c=V[(edge+2)%3];
    double frame[3][3],side[3],offset[3];
    for(int k=0;k<3;++k){frame[0][k]=b[k]-a[k];side[k]=c[k]-a[k];offset[k]=r[k]-a[k];}
    const double length=v3nrm(frame[0]);
    v3cross(frame[0],side,frame[2]);
    const double norm=v3nrm(frame[2]);
    if(length==0.0 || norm==0.0) return;
    for(int k=0;k<3;++k){frame[0][k]/=length;frame[2][k]/=norm;}
    v3cross(frame[2],frame[0],frame[1]);
    const float triangle[3][3]={{0,0,0},{float(length),0,0},
        {float(v3dot(side,frame[0])),float(v3dot(side,frame[1])),0}};
    float point[3];
    for(int k=0;k<3;++k) point[k]=float(v3dot(offset,frame[k]));
    const double linear[]={p[3],p[2],p[1]};
    const double quadratic[3][3]={{p[9],0.5*p[8],0.5*p[7]},
        {0.5*p[8],p[6],0.5*p[5]},{0.5*p[7],0.5*p[5],p[4]}};
    double qa[3],slope[3],rotatedSlope[3],rotatedQuadratic[9],coefficients[10]{};
    for(int i=0;i<3;++i){
        qa[i]=v3dot(quadratic[i],a);
        slope[i]=linear[i]+2.0*qa[i];
    }
    for(int i=0;i<3;++i){
        rotatedSlope[i]=v3dot(slope,frame[i]);
        for(int j=0;j<3;++j){
            double qj[3];
            for(int k=0;k<3;++k)qj[k]=v3dot(quadratic[k],frame[j]);
            rotatedQuadratic[3*i+j]=v3dot(frame[i],qj);
        }
    }
    rad_hdiv::FieldQuadraticPolynomial(p[0]+v3dot(linear,a)+v3dot(a,qa),
                                      rotatedSlope,rotatedQuadratic,coefficients);
    const unsigned rotatedEdges=((edges>>edge)|(edges<<(3-edge)))&7u;
    float basis[10][3],field[3]{};
    rad_hdiv_cuda_float::QuadTriFieldBasisImpl(triangle,point,rotatedEdges,basis);
    for(int i=0;i<10;++i)for(int k=0;k<3;++k)field[k]+=float(coefficients[i])*basis[i][k];
    for(int k=0;k<3;++k) value[k]=double(field[0])*frame[0][k]+double(field[1])*frame[1][k]+double(field[2])*frame[2][k];
}

__device__ inline void flatFieldHost(const FlatDevice& d,std::size_t cellCount,std::size_t hosts,std::size_t g,const double* poly,const double* r,double* out,int* invalid,bool fp32){
    const double* p=poly+g*flatFieldStride;
    bool empty=true;for(std::size_t i=0;i<flatFieldStride&&empty;++i)empty=p[i]==0.0;if(empty)return;
    const bool cell=g<cellCount;
    if(d.curved){
        if(cell){rad_hdiv::FieldCurvedTetSource source;const double* X=d.cellNodes+30*g;
            for(int i=0;i<10;++i)for(int k=0;k<3;++k)source.nodes[i][k]=X[3*i+k];
            for(int i=0;i<4;++i)source.coefficient[i]=p[i];
            rad_hdiv_cuda::AddCurvedTet(source,r,out,d.gl,d.gw,d.nq);
        }else{rad_hdiv::FieldCurvedTriSource source;const double* X=d.faceNodes+18*(g-cellCount);
            for(int i=0;i<6;++i)for(int k=0;k<3;++k)source.nodes[i][k]=X[3*i+k];
            for(int i=0;i<6;++i)source.coefficient[i]=p[i];
            rad_hdiv_cuda::AddCurvedTriangle(source,r,out,d.gl,d.gw,d.nq);}
        return;
    }
    double value[3]={0.0,0.0,0.0};
    if(cell){const double* X=d.cellNodes+12*g;double c[3],V[4][3],lr[3];
        for(int k=0;k<3;++k){c[k]=0.25*(X[k]+X[3+k]+X[6+k]+X[9+k]);lr[k]=r[k]-c[k];for(int i=0;i<4;++i)V[i][k]=X[3*i+k]-c[k];}
        if (fp32) {
            float vertices[4][3],point[3],coefficients[20],result[3]{};
            for(int k=0;k<3;++k) {
                point[k]=float(lr[k]);
                for(int i=0;i<4;++i) vertices[i][k]=float(V[i][k]);
            }
            for(int i=0;i<20;++i) coefficients[i]=float(p[i]);
            rad_hdiv_cuda_float::TetVolFieldCubic(vertices,point,coefficients,result);
            for(int k=0;k<3;++k) value[k]=result[k];
        } else {
            rad_hdiv_cuda::TetVolFieldCubic(V,lr,p,value);
        }
    }else{const double* X=d.faceNodes+9*(g-cellCount);double c[3],V[3][3],lr[3],basis[10][3];
        for(int k=0;k<3;++k){c[k]=(X[k]+X[3+k]+X[6+k])/3.0;lr[k]=r[k]-c[k];for(int i=0;i<3;++i)V[i][k]=X[3*i+k]-c[k];}
        double normal[3];
        const unsigned edges=rad_hdiv_cuda::TriangleBoundaryEdges(V,lr,normal);
        if (edges && !flatBoundaryCancels(d,cellCount,hosts,g,poly,r,edges,normal)) {
            atomicOr(invalid,2);
            return;
        }
        if (fp32) {
            flatTriangleField32(V,lr,p,edges,value);
        } else {
            rad_hdiv_cuda::QuadTriFieldBasisImpl(V,lr,edges,basis);
            for(int k=0;k<3;++k)for(int i=0;i<10;++i)value[k]+=p[i]*basis[i][k];
        }
    }
    for(int k=0;k<3;++k)out[k]+=value[k];
}
__global__ void flatFieldMoments(FlatDevice d,std::size_t cellCount,std::size_t count,
    const double* poly,rad_hdiv::FieldMultipole* hosts,int* invalid){
    const auto g=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(g>=count)return;
    const double* p=poly+g*flatFieldStride;
    auto& host=hosts[g];
    const bool cell=g<cellCount;
    const double* nodes=cell?d.cellNodes+12*g:d.faceNodes+9*(g-cellCount);
    const int vertices=cell?4:3;
    for(int axis=0;axis<3;++axis){
        host.center[axis]=0;
        for(int i=0;i<vertices;++i)host.center[axis]+=nodes[3*i+axis]/vertices;
    }
    host.radius2=0;
    for(int i=0;i<vertices;++i)host.radius2=fmax(host.radius2,rad_hdiv::FieldSquaredDistance(nodes+3*i,host.center));
    if(!(host.radius2>0&&isfinite(host.radius2))){atomicExch(invalid,1);return;}
    for(double& value : host.moments)value=0;
    if(cell){
        double v[4][3];
        for(int i=0;i<4;++i)for(int axis=0;axis<3;++axis)v[i][axis]=nodes[3*i+axis];
        rad_hdiv::IntegrateFarHostSimplex(host,v,host.center,p,3);
    }else{
        double v[3][3];
        for(int i=0;i<3;++i)for(int axis=0;axis<3;++axis)v[i][axis]=nodes[3*i+axis];
        rad_hdiv::IntegrateFarHostSimplex(host,v,host.center,p,2);
    }
    for(double value : host.moments)if(!isfinite(value))atomicExch(invalid,1);
}
// One block per (probe, term); its threads share the hosts, then reduce.
__global__ void flatFieldRows(FlatDevice d,std::size_t cellCount,std::size_t hosts,const double* poly,const double* probes,std::size_t firstRow,double* rows,const rad_hdiv::FieldMultipole* moments,unsigned long long* farPairs,bool mixed,int* invalid,bool fp32){
    __shared__ double shared[hexFieldThreads];
    const auto row=firstRow+std::size_t(blockIdx.x);const std::size_t terms=1+std::size_t(d.imageCount),probe=row/terms;const int img=int(row%terms);
    double rm[3];if(img)hexImagePoint(d.images[img-1],probes+3*probe,rm);else for(int k=0;k<3;++k)rm[k]=probes[3*probe+k];
    double sum[3]={0.0,0.0,0.0};
    double farCount=0;
    for(std::size_t g=threadIdx.x;g<hosts;g+=hexFieldThreads){
        if(moments&&(mixed?rad_hdiv::AddFarHostFieldMixed(moments[g],rm,sum):rad_hdiv::AddFarHostField(moments[g],rm,sum))){++farCount;continue;}
        flatFieldHost(d,cellCount,hosts,g,poly,rm,sum,invalid,fp32);
    }
    if(moments){farCount=hexFieldBlockSum(farCount,shared);if(threadIdx.x==0&&farCount>0)atomicAdd(farPairs,static_cast<unsigned long long>(farCount));}
    for(int k=0;k<3;++k)sum[k]=hexFieldBlockSum(sum[k],shared);
    if(threadIdx.x==0){double image[3];
        if(img)hexImageVector(d.images[img-1],sum,image);else for(int k=0;k<3;++k)image[k]=sum[k];
        const double sign=img?d.images[img-1].sign:1.0;
        for(int k=0;k<3;++k)rows[3*row+k]=sign*image[k];}
}
// x is the prepared FE state; the Resident supplies q = B x on its own stream and device.
inline HexFieldResult flatDeviceField(const FlatBlock& block,Resident& resident,const HostVector<double>& x,const HostVector<double>& points,bool multipole,bool mixed,bool fp32){
    const bool expand = multipole && !block.curved;
    if (mixed && !expand) throw std::invalid_argument("Mixed field precision requires affine TET multipoles");
    if(block.hex||!block.hostTypes.empty())throw std::invalid_argument("Device field evaluation has no route for this geometry family");
    if(points.empty()||points.size()%3||x.size()!=resident.fieldStateSize())throw std::invalid_argument("Device field evaluation requires (points,3) probes and the prepared state");
    for(double v:points)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite field probe");
    for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite field state");
    const std::size_t probes=points.size()/3,terms=1+block.images.size(),rowCount=checkedProduct(probes,terms),n=block.charges();
    if(rowCount>std::size_t(INT_MAX))throw std::invalid_argument("Device field probes exceed the launch range");
    const std::size_t cellCount=block.cellCount(),hosts=cellCount+block.faceCount();
    HexFieldResult result;result.route=block.curved?"device-curved-tet-direct":"device-flat-tet-polynomial";
    cudaStream_t stream=resident.executionStream();
    auto record=[&](const char* payload,const char* direction,std::size_t bytes){result.transfers.push_back({payload,direction,bytes});};
    // The charges of each host, in the order of the charge list: the coefficients sum deterministically.
    HostVector<std::size_t> first(hosts+1,0,HostFaultAllocator<std::size_t>("flat.field-first"));
    HostVector<int> order(n,0,HostFaultAllocator<int>("flat.field-order"));
    for(std::size_t a=0;a<n;++a){const std::size_t g=std::size_t(block.host[a])+(block.kind[a]?cellCount:0);
        if(block.host[a]<0||g>=hosts)throw std::invalid_argument("Invalid field charge host");++first[g+1];}
    for(std::size_t g=0;g<hosts;++g)first[g+1]+=first[g];
    {HostVector<std::size_t> next(first.begin(),first.end()-1,HostFaultAllocator<std::size_t>("flat.field-next"));
        for(std::size_t a=0;a<n;++a)order[next[std::size_t(block.host[a])+(block.kind[a]?cellCount:0)]++]=int(a);}
    result.ownedBytes=flatSum(FlatPrepared::workspaceBytes(block),flatSum(checkedProduct(rowCount,3*sizeof(double)),
        checkedProduct(checkedProduct(hosts,flatFieldStride)+n+x.size()+2*points.size(),sizeof(double))));
    if(expand)result.ownedBytes=flatSum(result.ownedBytes,flatSum(checkedProduct(hosts,sizeof(rad_hdiv::FieldMultipole)),sizeof(unsigned long long)));
    flatReserve(result.ownedBytes,"Device field evaluation would exceed the GPU reserve");
    uploadHexFieldFarGauss();
    std::size_t gaussBytes=sizeof(rad_hdiv_cuda::GaussLegendreTable);
    if (fp32) {
        const auto source=makeHexFieldFarGauss();
        rad_hdiv_cuda_float::GaussLegendreTable table{};
        for(int n=0;n<=rad_hdiv_cuda::FAR_MAX_NODES;++n)
            for(int i=0;i<rad_hdiv_cuda::FAR_MAX_NODES;++i){
                table.x[n][i]=float(source.x[n][i]);
                table.w[n][i]=float(source.w[n][i]);
            }
        check(cudaMemcpyToSymbol(rad_hdiv_cuda_float::DeviceFarGauss,&table,sizeof(table)));
        gaussBytes+=sizeof(table);
    }
    record("field_far_gauss","H2D",gaussBytes);
    FlatPrepared prepared;int code=0;prepared.prepare(block,stream,result.transfers,result.launches,code,false);
    const FlatDevice d=prepared.device();
    Buffer<std::size_t> hostFirst;Buffer<int> hostOrder;Buffer<double> state,charges,probe,poly,rows,field;
    hostFirst.upload(first);record("field_host_first","H2D",checkedProduct(first.size(),sizeof(std::size_t)));
    hostOrder.upload(order);record("field_host_order","H2D",checkedProduct(order.size(),sizeof(int)));
    state.upload(x);record("field_state","H2D",checkedProduct(x.size(),sizeof(double)));
    probe.upload(points);record("field_probes","H2D",checkedProduct(points.size(),sizeof(double)));
    charges.allocate(n);resident.chargeProducts(state.data,charges.data);
    poly.allocate(checkedProduct(hosts,flatFieldStride));
    flatFieldPolynomials<<<unsigned((hosts+127)/128),128,0,stream>>>(d,cellCount,hosts,hostFirst.data,hostOrder.data,charges.data,poly.data,prepared.invalid.data);check(cudaGetLastError());++result.launches;
    if(prepared.flag(stream,result.transfers,"field_polynomial_flag")!=0)throw std::runtime_error("Device field polynomial is nonfinite");
    Buffer<rad_hdiv::FieldMultipole> moments;
    Buffer<unsigned long long> farPairs;
    if (expand) {
        moments.allocate(hosts);
        farPairs.allocate(1);
        check(cudaMemsetAsync(farPairs.data,0,sizeof(unsigned long long),stream));
        flatFieldMoments<<<unsigned((hosts+127)/128),128,0,stream>>>(d,cellCount,hosts,poly.data,moments.data,prepared.invalid.data);
        check(cudaGetLastError());++result.launches;
        if (prepared.flag(stream,result.transfers,"field_multipole_flag")!=0) throw std::runtime_error("Invalid device field multipole");
    }
    result.farPairs=0;
    result.exactPairs=checkedProduct(rowCount,hosts);
    result.fieldRule=multipole?"multipole":"direct";
    rows.allocate(checkedProduct(rowCount,3));field.allocate(points.size());
    // A curved host integrates its map at every probe, so its launches stay one row long.
    const std::size_t launchRows=block.curved?1:fieldLaunchRows(rowCount);
    for(std::size_t begin=0;begin<rowCount;begin+=launchRows){const auto here=std::min(launchRows,rowCount-begin);
        flatFieldRows<<<unsigned(here),hexFieldThreads,0,stream>>>(d,cellCount,hosts,poly.data,probe.data,begin,rows.data,moments.data,farPairs.data,mixed,prepared.invalid.data,fp32);
        check(cudaGetLastError());if(block.curved)check(cudaStreamSynchronize(stream));++result.launches;}
    hexFieldReduce<<<unsigned((probes+63)/64),64,0,stream>>>(probes,terms,rows.data,field.data,prepared.invalid.data);check(cudaGetLastError());++result.launches;
    const int fieldStatus=prepared.flag(stream,result.transfers,"field_flag");
    if(fieldStatus&2)throw std::runtime_error("Device field: undefined charged edge or vertex field");
    if(fieldStatus!=0)throw std::runtime_error("Device field evaluation produced a nonfinite value");
    result.field.resize(points.size());
    check(cudaMemcpyAsync(result.field.data(),field.data,points.size()*sizeof(double),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));
    record("field_values","D2H",points.size()*sizeof(double));
    if (expand) {
        unsigned long long count=0;
        check(cudaMemcpyAsync(&count,farPairs.data,sizeof(count),cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));
        record("field_far_pairs","D2H",sizeof(count));
        if(count>result.exactPairs)throw std::runtime_error("Invalid device field pair count");
        result.farPairs=std::size_t(count);
        result.exactPairs-=result.farPairs;
    }
    return result;
}
} // namespace radia_hmatrix_cuda
