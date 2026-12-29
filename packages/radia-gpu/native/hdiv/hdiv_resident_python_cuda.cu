// Device-generated charge Gram, B and B^T; resident kernels shared with the standalone MEX gateway.
#include "hdiv_resident_python_api.hpp"
#include "hmatrix_material_solver.cuh"
#include "hmatrix_nonlinear_material.cuh"
#include "hdiv_flat_gram.cuh"
#include "hdiv_flat_diagnostic.cuh"
#include "hdiv_flat_aca.cuh"
#include "hdiv_hex_two_stage.cuh"
#include "hdiv_aca_diagnostic.cuh"
#include "hdiv_flat_charge_map.cuh"
#include "hdiv_flat_field.cuh"
#include "classic_field.cuh"
#include <map>
#include <mutex>
#include <sstream>
#include <atomic>
#ifdef RADIA_PYTHON_LATTICE_FFT
#include <cufft.h>
#endif
namespace radia_hdiv_python {
NewtonResult nonlinearBridge(radia_hmatrix_cuda::Resident&,radia_hdiv_bh::MaterialOperator&,const radia_hmatrix_cuda::HostVector<double>&,const radia_hmatrix_cuda::HostVector<double>&,const NewtonOptions&);
LinearResult linearBridge(radia_hmatrix_cuda::Resident&,radia_hdiv_bh::MassOperator&,const radia_hmatrix_cuda::HostVector<double>&,const LinearOptions&);
LinearResult stageStepBridge(radia_hmatrix_cuda::Resident&,radia_hdiv_bh::MaterialOperator&,
    radia_hdiv_bh::MaterialOperator*,const radia_hmatrix_cuda::HostVector<double>&,const LinearOptions&);
LinearResult adjointBridge(radia_hmatrix_cuda::Resident&,radia_hdiv_bh::MaterialOperator&,const radia_hmatrix_cuda::HostVector<double>&,const radia_hmatrix_cuda::HostVector<double>&,const LinearOptions&);

namespace {
// Named device bytes known before any allocation, summed as a conservative
// setup bound. ACA factor storage and the rank-sized plan buffers are known
// only after compression; their allocation sites keep live reserve checks.
struct ChargeBudget {
    static constexpr std::size_t count=6;
    static constexpr const char* names[count]={"charge_prepare","charge_map","charge_map_scratch","resident_vectors","gram_dense","aca_batch_scratch"};
    std::size_t bytes[count]{};
    std::size_t total()const{std::size_t t=0;for(auto b:bytes)t=radia_hmatrix_cuda::flatSum(t,b);return t;}
    std::size_t limiting()const{std::size_t k=0;for(std::size_t i=1;i<count;++i)if(bytes[i]>bytes[k])k=i;return k;}
};
ChargeBudget chargeBudget(const radia_hmatrix_cuda::FlatBlock& block,const FlatInput& input,const ChargeMapInput& charges,bool aca){
    using radia_hmatrix_cuda::checkedProduct;using radia_hmatrix_cuda::flatSum;
    const auto n=block.charges(),dofs=charges.dofs,nnz=radia_hdiv_bh::FlatChargeMapBuilder::nonzeros(charges);
    ChargeBudget b;
    b.bytes[0]=flatSum(radia_hmatrix_cuda::FlatPrepared::workspaceBytes(block),aca?checkedProduct(n,2*sizeof(double))+2*sizeof(int):0);
    b.bytes[1]=flatSum(checkedProduct(flatSum(checkedProduct(2,nnz),n+dofs+2),sizeof(std::size_t)),checkedProduct(flatSum(checkedProduct(2,nnz),dofs),sizeof(double)));
    b.bytes[2]=radia_hdiv_bh::FlatChargeMapBuilder::scratchBound(input,charges);
    b.bytes[3]=checkedProduct(flatSum(checkedProduct(5,n),1),sizeof(double));
    b.bytes[4]=aca?0:checkedProduct(checkedProduct(n,n),sizeof(double));
    b.bytes[5]=aca?radia_hmatrix_cuda::FlatAcaOracle::batchScratchBytes:0;
    std::size_t free,total;radia_hmatrix_cuda::check(cudaMemGetInfo(&free,&total));
    const auto reserve=radia_hmatrix_cuda::reserveBytes(total),available=free>reserve?free-reserve:0,need=b.total();
    if(need>available){const auto k=b.limiting();std::ostringstream m;
        m<<"Flat charge device budget exceeded: "<<need<<" bytes needed, "<<available<<" free above the reserve; limiting term "
         <<ChargeBudget::names[k]<<" = "<<b.bytes[k]<<" bytes";throw std::runtime_error(m.str());}
    return b;
}
radia_hmatrix_cuda::FlatBlock flatBlock(const FlatInput& input,bool canonical=false);
__device__ inline void pointHostAddresses(std::size_t index,std::size_t cellEnd,std::size_t cellStride,
    std::size_t faceStride,std::size_t& host,std::size_t& local,bool& surface) {
    surface=index>=cellEnd;
    if(surface)index-=cellEnd;
    const auto stride=surface?faceStride:cellStride;
    host=index/stride;
    local=index%stride;
}
__global__ void pointFmmScatter(std::size_t points,std::size_t volumePoints,std::size_t volumeCharges,
    std::size_t cellPoints,std::size_t facePoints,const int* permutation,const double* cellStencil,
    const double* faceStencil,const double* charges,double* output){
    const auto row=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(row>=points)return;
    std::size_t host,local;bool surface;
    pointHostAddresses(std::size_t(permutation[row]),volumePoints,cellPoints,facePoints,host,local,surface);
    const std::size_t modes=surface?4:8;
    const auto* weight=(surface?faceStencil:cellStencil)+local*modes;
    const auto* q=charges+(surface?volumeCharges:0)+host*modes;
    radia_hmatrix_cuda::CompensatedDeviceSum value;
    for(std::size_t mode=0;mode<modes;++mode)value.addProduct(weight[mode],q[mode]);
    output[2*row]=value.get();
    output[2*row+1]=0.;
}
__global__ void pointFmmGather(std::size_t charges,std::size_t volumeCharges,std::size_t volumePoints,
    std::size_t cellPoints,std::size_t facePoints,const int* inverse,const double* cellStencil,
    const double* faceStencil,const double* potential,double* output){
    const auto row=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(row>=charges)return;
    std::size_t host,mode;bool surface;
    pointHostAddresses(row,volumeCharges,8,4,host,mode,surface);
    const std::size_t count=surface?facePoints:cellPoints,modes=surface?4:8;
    const auto* order=inverse+(surface?volumePoints:0)+host*count;
    const auto* weights=(surface?faceStencil:cellStencil)+mode;
    radia_hmatrix_cuda::CompensatedDeviceSum value;
    for(std::size_t site=0;site<count;++site)
        value.addProduct(weights[site*modes],potential[2*std::size_t(order[site])]);
    output[row]+=value.get();
}
class PointFmmAction final : public radia_hmatrix_cuda::ResidentChargeAction {
    std::shared_ptr<PointFmmPlan> plan;
    radia_hmatrix_cuda::Buffer<int> permutation,inverse;
    radia_hmatrix_cuda::Buffer<double> cellWeights,faceWeights;
    std::size_t points,charges,cellPoints,facePoints,volumePoints,volumeCharges,bytes;
    cudaEvent_t inputReady=nullptr,outputReady=nullptr;
public:
    PointFmmAction(const PointFmmActionInput& input,const FlatInput& flat,std::size_t n)
      :plan(input.plan),points(plan->size()),charges(n),cellPoints(input.cellWeights.size()/8),
       facePoints(input.faceWeights.size()/4),volumePoints(0),volumeCharges(0),bytes(0){
        using namespace radia_hmatrix_cuda;
        if(!points||points>std::size_t(INT_MAX)||!cellPoints||!facePoints||
           input.cellWeights.size()%8||input.faceWeights.size()%4)
            throw std::invalid_argument("Invalid point FMM reference stencils");
        const auto cells=flat.cells.size()/81,faces=flat.faces.size()/27;
        volumePoints=checkedProduct(cells,cellPoints);
        volumeCharges=checkedProduct(cells,8);
        if(points!=flatSum(volumePoints,checkedProduct(faces,facePoints))||
           charges!=flatSum(volumeCharges,checkedProduct(faces,4)))
            throw std::invalid_argument("Point FMM requires every affine BDM1 HEX and face mode");
        for(std::size_t c=0;c<charges;++c){
            const bool surface=c>=volumeCharges;
            const auto offset=surface?c-volumeCharges:c;
            if(flat.kind[c]!=int(surface)||std::size_t(flat.host[c])!=offset/(surface?4:8))
                throw std::invalid_argument("Point FMM charge host order differs from the native BDM1 basis");
            const std::size_t mode=offset%(surface?4:8),anchor=(surface?volumeCharges:0)+mode;
            for(std::size_t axis=0;axis<3;++axis)
                if(flat.expo[3*c+axis]!=flat.expo[3*anchor+axis])
                    throw std::invalid_argument("Point FMM requires a common exponent order within each host kind");
        }
        for(const auto* weights:{&input.cellWeights,&input.faceWeights})
            for(double value:*weights)if(!std::isfinite(value))
                throw std::invalid_argument("Nonfinite point FMM reference stencil");
        int device;
        check(cudaGetDevice(&device));
        for(auto pointer:{plan->sourcePointer(),plan->targetPointer()}){
            cudaPointerAttributes attr{};
            check(cudaPointerGetAttributes(&attr,reinterpret_cast<const void*>(pointer)));
            if(attr.type!=cudaMemoryTypeDevice||attr.device!=device)
                throw std::invalid_argument("Point FMM buffer belongs to another device");
        }
        HostVector<int> forward(plan->leafOrder(),plan->leafOrder()+points);
        HostVector<int> backward(points,-1);
        for(std::size_t p=0;p<points;++p){
            const auto original=std::size_t(forward[p]);
            if(original>=points||backward[original]>=0)
                throw std::invalid_argument("Invalid point FMM leaf permutation");
            backward[original]=int(p);
        }
        bytes=flatSum(checkedProduct(2*points,sizeof(int)),
                      checkedProduct(input.cellWeights.size()+input.faceWeights.size(),sizeof(double)));
        flatReserve(bytes,"Point FMM scatter/gather exceeds the GPU reserve");
        permutation.upload(forward);inverse.upload(backward);
        cellWeights.upload(input.cellWeights);faceWeights.upload(input.faceWeights);
        check(cudaEventCreateWithFlags(&inputReady,cudaEventDisableTiming));
        try {check(cudaEventCreateWithFlags(&outputReady,cudaEventDisableTiming));}
        catch(...){cudaEventDestroy(inputReady);throw;}
    }
    ~PointFmmAction()override{
        if(outputReady)cudaEventDestroy(outputReady);
        if(inputReady)cudaEventDestroy(inputReady);
    }
    std::size_t deviceBytes()const override{return bytes+plan->exposedBufferBytes();}
    std::size_t geometryUploadBytes()const{return bytes;}
    void add(const double* q,double* gram,cudaStream_t stream)override{
        using namespace radia_hmatrix_cuda;
        auto* source=reinterpret_cast<double*>(plan->sourcePointer());
        auto* result=reinterpret_cast<const double*>(plan->targetPointer());
        pointFmmScatter<<<unsigned((points+255)/256),256,0,stream>>>(points,volumePoints,volumeCharges,
            cellPoints,facePoints,permutation.data,cellWeights.data,faceWeights.data,q,source);
        check(cudaGetLastError());
        {
            // The r22 backend has one CUDA default queue and mutable replay setup.
            static std::mutex queueGuard;
            std::lock_guard<std::mutex> guard(queueGuard);
            auto fmmStream=reinterpret_cast<cudaStream_t>(plan->streamToken());
            if(fmmStream!=stream){
                check(cudaEventRecord(inputReady,stream));
                check(cudaStreamWaitEvent(fmmStream,inputReady,0));
            }
            plan->enqueue();
            if(fmmStream!=reinterpret_cast<cudaStream_t>(plan->streamToken()))
                throw std::runtime_error("Fork CUDA stream changed during point FMM replay");
            if(fmmStream!=stream){
                check(cudaEventRecord(outputReady,fmmStream));
                check(cudaStreamWaitEvent(stream,outputReady,0));
            }
        }
        pointFmmGather<<<unsigned((charges+255)/256),256,0,stream>>>(charges,volumeCharges,volumePoints,
            cellPoints,facePoints,inverse.data,cellWeights.data,faceWeights.data,result,gram);
        check(cudaGetLastError());
    }
};
class Operator final:public DeviceOperator {
    std::mutex mutex;
    radia_hmatrix_cuda::HostUnique<radia_hmatrix_cuda::Resident> resident;
    const std::size_t dimension;
    const bool gramOnly=false;
    radia_hmatrix_cuda::HostUnique<radia_hmatrix_cuda::FlatBlock> fieldBlock;
public:
    Assembly record;
    Operator(const radia_hmatrix_cuda::Plan& plan,const radia_hmatrix_cuda::AnalyticBlock& block):dimension(plan.n),gramOnly(true) {
        resident=radia_hmatrix_cuda::makeHostUnique<radia_hmatrix_cuda::Resident>("python.resident-object",plan,nullptr,0);
        resident->assemble(block);
        record={"device-analytic-constant-block",plan.n,std::max(resident->ownedBytes,resident->setupPeakOwnedBytes),3,{}};
        record.compression="dense";
        planTransfer(plan);
        record.transfers.push_back({"analytic_geometry","H2D",block.sources.size()*sizeof(radia_hmatrix_cuda::AnalyticSource)+block.quadrature.size()*sizeof(radia_hmatrix_cuda::QuadraturePoint)});
    }
    bool tiled()const{return resident->tileCoefficientBytes()!=0;}
    std::size_t coefficientBytes()const{return tiled()?resident->tileCoefficientBytes():resident->packedCoefficientBytes();}
    // B and B^T are generated on the device from NGSolve tables; no CSR crosses.
    // Change of the charge basis of a pure HEX mesh: entry (a, c) for cells, then for faces. Every host lists the same exponents.
    static radia_hmatrix_cuda::HostVector<double> recentring(const FlatInput& flat,const ChargeMapInput& charges,double shift){
        const std::size_t cm=charges.cellMonomials,fm=charges.faceMonomials,first=charges.cellClass.size()*cm;
        if(!(cm==27&&fm==9||cm==8&&fm==4)||flat.host.size()!=first+charges.faceClass.size()*fm)throw std::invalid_argument("The HEX pair Gram needs 27 charges per cell and 9 per face, or 8 and 4");
        for(std::size_t i=0;i<flat.host.size();++i){const std::size_t from=i<first?i%cm:first+(i-first)%fm;
            for(int c=0;c<3;++c)if(flat.expo[3*i+c]!=flat.expo[3*from+c])throw std::invalid_argument("HEX charges must list the same exponents on every host");}
        radia_hmatrix_cuda::HostVector<double> m(cm*cm+fm*fm,0.);
        // Powers of xi are functions, xi^a = sum_c R(a,c;1/2) (xi-1/2)^c, so a density with raw coefficients q has centred ones R^T q.
        for(std::size_t a=0;a<cm;++a)for(std::size_t c=0;c<cm;++c)m[c*cm+a]=radia_hmatrix_cuda::hex_two_stage::recentre(&flat.expo[3*a],&flat.expo[3*c],shift);
        if(!charges.faceClass.empty())for(std::size_t a=0;a<fm;++a)for(std::size_t c=0;c<fm;++c)
            m[cm*cm+c*fm+a]=radia_hmatrix_cuda::hex_two_stage::recentre(&flat.expo[3*(first+a)],&flat.expo[3*(first+c)],shift);
        return m;
    }
    static ChargeMapInput centred(const FlatInput& flat,const ChargeMapInput& charges){
        const auto m=recentring(flat,charges,.5);
        ChargeMapInput out=charges;
        const auto change=[](radia_hmatrix_cuda::HostVector<double>& table,const double* change,std::size_t n,std::size_t width){
            for(std::size_t at=0;at+n*width<=table.size();at+=n*width)for(std::size_t w=0;w<width;++w){
                double column[27];
                for(std::size_t a=0;a<n;++a)column[a]=table[at+a*width+w];
                for(std::size_t c=0;c<n;++c){double sum=0.;for(std::size_t a=0;a<n;++a)sum+=change[c*n+a]*column[a];table[at+c*width+w]=sum;}
            }
        };
        change(out.cellTables,m.data(),charges.cellMonomials,charges.cellWidth);
        change(out.faceTables,m.data()+charges.cellMonomials*charges.cellMonomials,charges.faceMonomials,charges.faceWidth);
        return out;
    }
    // The dense oracle allocates its workspace after B is built; ACA factors
    // and prepared charges are already live while the resident and B exist.
    template<class Oracle>
    // The checked charge budget and the live reserve checks replace the fixed
    // 2 GiB combined setup bound on this route.
    Operator(const radia_hmatrix_cuda::Plan& plan,Oracle& oracle,bool oracleLive,const FlatInput& flat,const ChargeMapInput& charges,const ChargeBudget& budget)
      :dimension(charges.dofs) {
        radia_hdiv_bh::FlatChargeMapBuilder builder;
        resident=radia_hmatrix_cuda::makeHostUnique<radia_hmatrix_cuda::Resident>("python.resident-object",plan,nullptr,0);
        resident->buildChargeMap(charges.dofs,builder.nonzeros(charges),radia_hdiv_bh::FlatChargeMapBuilder::scratchBound(flat,charges),
            [&](radia_hmatrix_cuda::DeviceMap& B,radia_hmatrix_cuda::DeviceMap& BT){
                if constexpr(std::is_same_v<Oracle,radia_hmatrix_cuda::HexTwoStageOracle>)builder.build(flat,centred(flat,charges),B,BT);
                else builder.build(flat,charges,B,BT);});
        if constexpr(std::is_same_v<Oracle,radia_hmatrix_cuda::HexTwoStageOracle>){
            const auto raw=recentring(flat,charges,-.5);
            resident->setRawBasis(raw,charges.cellClass.size(),charges.cellMonomials,charges.faceMonomials);
            oracle.record("charge_basis","H2D",raw.size()*sizeof(double));
        }
        resident->materializeDeferred(plan,oracle);
        if(!flat.patchDofs.empty()){
            resident->preparePatches(plan,flat.patchDofs,flat.patchWidth,flat.fp32Pairs);
            oracle.transfers.push_back({"patch_tables","H2D",resident->patches->indexUploadBytes});
            oracle.transfers.push_back({"patch_charge_indices","D2H",resident->patches->indexDownloadBytes});
        }
        if(std::is_same_v<Oracle,radia_hmatrix_cuda::HexTwoStageOracle> ||
           (flat.compression=="aca" && (flat.family=="affine-tet" || flat.family=="curved-tet"))){
            if constexpr(std::is_same_v<Oracle,radia_hmatrix_cuda::FlatAcaOracle>){
                if(!plan.sources.empty())oracle.convertFactors(*resident);
            }
            resident->storeTiles(plan,flat.fp32Pairs);
            if(resident->tileTaskBytes())oracle.transfers.push_back({"matrix_tiles","H2D",resident->tileTaskBytes()});
        }
        resident->setupPeakOwnedBytes=resident->ownedBytes+(oracleLive?oracle.ownedBytes+builder.scratchBytes:std::max(oracle.ownedBytes,builder.scratchBytes));
        record={flat.family=="mixed"?"device-mixed":flat.family=="hex"?"device-hex":flat.family=="curved-tet"?"device-curved-tet":"device-flat-tet",plan.n,resident->setupPeakOwnedBytes,oracle.launches+builder.launches,{}};
        record.compression=flat.compression;
        record.reportsPairCounts=flat.fp32Pairs;record.pairCounts=oracle.pairCounts;
        fieldBlock=radia_hmatrix_cuda::makeHostUnique<radia_hmatrix_cuda::FlatBlock>("python.field-block",flatBlock(flat));
        if(charges.curved){fieldBlock->cellMassRule.assign(charges.cellRule.begin(),charges.cellRule.end());fieldBlock->faceMassRule.assign(charges.faceRule.begin(),charges.faceRule.end());}
        for(std::size_t i=0;i<ChargeBudget::count;++i)record.budget.push_back({ChargeBudget::names[i],budget.bytes[i]});
        planTransfer(plan);
        for(const auto& t:builder.transfers)record.transfers.push_back({t.payload,t.direction,t.bytes});
        for(const auto& t:oracle.transfers)record.transfers.push_back({t.payload,t.direction,t.bytes});
    }
    void setPointFmm(const PointFmmActionInput& spec,const FlatInput& flat,std::size_t charges){
        auto action=std::make_shared<PointFmmAction>(spec,flat,charges);
        const auto uploads=action->geometryUploadBytes();
        resident->setChargeAction(std::move(action));
        record.transfers.push_back({"fmm_scatter_gather_geometry","H2D",uploads});
        record.setupBytes=std::max(record.setupBytes,resident->setupPeakOwnedBytes);
    }
    template<class Action>
    Operator(const FlatInput& flat, const ChargeMapInput& charges, std::shared_ptr<Action> action)
        : dimension(charges.dofs)
    {
        using namespace radia_hmatrix_cuda;
        radia_hdiv_bh::FlatChargeMapBuilder builder;
        const auto count = flat.host.size();
        resident = makeHostUnique<Resident>("python.resident-object", count);
        resident->buildChargeMap(charges.dofs, builder.nonzeros(charges), builder.scratchBound(flat, charges),
            [&](DeviceMap& B, DeviceMap& BT) { builder.build(flat, charges, B, BT); });
        fieldBlock = makeHostUnique<FlatBlock>("python.field-block", flatBlock(flat));
        resident->setChargeAction(action);
        action->bind(resident->executionStream());
        record = {"device-hex", count, resident->setupPeakOwnedBytes, builder.launches, {}};
        record.compression = "lattice-fft";
        for (const auto& t : builder.transfers)
            record.transfers.push_back({t.payload, t.direction, t.bytes});
        for (const auto& t : action->transfers())
            record.transfers.push_back({t.payload, t.direction, t.bytes});
    }
    // Resident construction uploads O(n) plan indices and any host-held coefficients; device-built plans hold none.
    void planTransfer(const radia_hmatrix_cuda::Plan& plan){
        const auto index=sizeof(std::size_t);
        record.transfers.push_back({"resident_plan","H2D",plan.directions.size()*sizeof(radia_hmatrix_cuda::Direction)+
            (plan.permutation.size()+plan.rowOffsets.size()+plan.partialIndices.size())*index+(plan.scale.size()+plan.coefficients.size())*sizeof(double)});
    }
    radia_hmatrix_cuda::HostVector<double> apply(const radia_hmatrix_cuda::HostVector<double>& x)override {
        std::lock_guard<std::mutex> lock(mutex);
        if(!resident)throw std::runtime_error("HDiv resident has been closed");
        resident->upload(x);resident->apply(1);const auto y=resident->download();
        return {y.begin(),y.end()};
    }
    NewtonResult solve_nonlinear(radia_hdiv_bh::MaterialOperator& material,const radia_hmatrix_cuda::HostVector<double>& rhs,const radia_hmatrix_cuda::HostVector<double>& initial,const NewtonOptions& options)override{
        std::lock_guard<std::mutex> lock(mutex);if(!resident)throw std::invalid_argument("HDiv resident has been closed");
        if(gramOnly)throw std::invalid_argument("The analytic Gram has no charge map or material solve");
        return nonlinearBridge(*resident,material,rhs,initial,options);
    }
    LinearResult solve_stage_step(radia_hdiv_bh::MaterialOperator& material,radia_hdiv_bh::MaterialOperator* vertices,
        const radia_hmatrix_cuda::HostVector<double>& rhs,const LinearOptions& options)override{
        std::lock_guard<std::mutex> lock(mutex);
        if(!resident||gramOnly)throw std::invalid_argument("Proximal stage solve requires a prepared charge map");
        return stageStepBridge(*resident,material,vertices,rhs,options);
    }
    LinearResult solve_adjoint(radia_hdiv_bh::MaterialOperator& material,const radia_hmatrix_cuda::HostVector<double>& state,
        const radia_hmatrix_cuda::HostVector<double>& rhs,const LinearOptions& options)override{
        std::lock_guard<std::mutex> lock(mutex);
        if(!resident||gramOnly)throw std::invalid_argument("Adjoint requires a prepared charge map");
        return adjointBridge(*resident,material,state,rhs,options);
    }
    LinearResult solve_linear(radia_hdiv_bh::MassOperator& mass,const radia_hmatrix_cuda::HostVector<double>& rhs,const LinearOptions& options)override{
        std::lock_guard<std::mutex> lock(mutex);if(!resident)throw std::invalid_argument("HDiv resident has been closed");
        if(gramOnly)throw std::invalid_argument("The analytic Gram has no charge map or material solve");
        return linearBridge(*resident,mass,rhs,options);
    }
    FieldResult field(const radia_hmatrix_cuda::HostVector<double>& x,const radia_hmatrix_cuda::HostVector<double>& points,bool multipole,bool mixed,bool fp32,bool gradient)override{
        std::lock_guard<std::mutex> lock(mutex);if(!resident)throw std::invalid_argument("HDiv resident has been closed");
        if(!fieldBlock)throw std::invalid_argument("Device field evaluation has no route for this geometry family");
        if(fp32&&(fieldBlock->hex||fieldBlock->curved))
            throw std::invalid_argument("FP32 field precision requires affine TET sources");
        if(gradient&&!fieldBlock->hex)throw std::invalid_argument("Device field gradient has no route for TET meshes; use the CPU evaluator");
        auto computed=fieldBlock->hex?radia_hmatrix_cuda::hexDeviceField(*fieldBlock,*resident,x,points,multipole,mixed,gradient):radia_hmatrix_cuda::flatDeviceField(*fieldBlock,*resident,x,points,multipole,mixed,fp32);
        FieldResult out;out.field.assign(computed.field.begin(),computed.field.end());out.launches=computed.launches;out.ownedBytes=computed.ownedBytes;out.route=computed.route;out.farPairs=computed.farPairs;out.exactPairs=computed.exactPairs;out.fieldRule=computed.fieldRule;
        for(const auto& t:computed.transfers)out.transfers.push_back({t.payload,t.direction,t.bytes});
        return out;
    }
    Assembly assembly()override {std::lock_guard<std::mutex> lock(mutex);return record;}
    bool singleLeafSymmetric()override {
        std::lock_guard<std::mutex> lock(mutex);
        if(!resident)throw std::runtime_error("Operator is closed");
        return resident->singleLeafSymmetric();
    }
    Stats stats()override {
        std::lock_guard<std::mutex> lock(mutex);
        return {dimension,resident?resident->ownedBytes:0,resident?resident->applications:0,!resident};
    }
    void close() override {
        decltype(resident) released;
        {
            std::lock_guard<std::mutex> lock(mutex);
            released = std::move(resident);
        }
    }
};
}
namespace {
radia_hmatrix_cuda::FlatBlock flatBlock(const FlatInput& input,bool canonical){
    radia_hmatrix_cuda::FlatBlock block;
    block.cells.assign(input.cells.begin(),input.cells.end());block.faces.assign(input.faces.begin(),input.faces.end());
    block.host.assign(input.host.begin(),input.host.end());block.kind.assign(input.kind.begin(),input.kind.end());
    block.expo.assign(input.expo.begin(),input.expo.end());block.farFactor=input.farFactor;block.fp32Pairs=input.fp32Pairs;
    if(input.family!="affine-tet"&&input.family!="curved-tet"&&input.family!="hex"&&input.family!="mixed")
        throw std::invalid_argument("Charge geometry family must be 'affine-tet', 'curved-tet', 'hex' or 'mixed'");
    if(input.hostTypes.empty()==(input.family=="mixed"))throw std::invalid_argument("Host types are required for family 'mixed' and rejected otherwise");
    block.curved=input.family=="curved-tet";block.hex=input.family=="hex"||input.family=="mixed";
    block.hostTypes.assign(input.hostTypes.begin(),input.hostTypes.end());
    if(block.fp32Pairs&&input.family=="mixed"&&std::none_of(block.hostTypes.begin(),block.hostTypes.end(),
            [](int type){return type==radia_hdiv_typed::tetHost||type==radia_hdiv_typed::triHost;}))
        throw std::invalid_argument("FP32 pair products require tetrahedral touching/near blocks");
    if(block.hex){
        if(input.hexRules.size()%3||input.hexBands.size()!=6)throw std::invalid_argument("HEX geometry requires (rule,point,weight) rows and six bands");
        radia_hmatrix_cuda::HostVector<double>* points[11]={&block.ruleOut,&block.ruleIn,&block.rulePair,&block.rulePairAffine,&block.ruleNear,&block.ruleInSelf,&block.ruleNearCell,&block.ruleFar[0],&block.ruleFar[1],&block.ruleFar[2],&block.ruleTangent};
        radia_hmatrix_cuda::HostVector<double>* weights[11]={&block.ruleOutW,&block.ruleInW,&block.rulePairW,&block.rulePairAffineW,&block.ruleNearW,&block.ruleInSelfW,&block.ruleNearCellW,&block.ruleFarW[0],&block.ruleFarW[1],&block.ruleFarW[2],&block.ruleTangentW};
        int previous=0;
        for(std::size_t i=0;i<input.hexRules.size();i+=3){const double r=input.hexRules[i];
            if(!(r>=0&&r<=10&&r==std::floor(r))||int(r)<previous)throw std::invalid_argument("HEX rule rows must be grouped by rule index 0..10");
            previous=int(r);points[previous]->push_back(input.hexRules[i+1]);weights[previous]->push_back(input.hexRules[i+2]);}
        block.nearGrade=input.hexBands[0];block.farInner=input.hexBands[1];block.innerSwitch=input.hexBands[2];
        for(int k=0;k<3;++k)block.farRatio[k]=input.hexBands[3+k];
    }else if(!input.hexRules.empty()||!input.hexBands.empty())throw std::invalid_argument("TET geometry takes no HEX rules");
    block.gl.assign(input.gl.begin(),input.gl.end());block.gw.assign(input.gw.begin(),input.gw.end());
    block.cellNumbers.assign(input.cellNumbers.begin(),input.cellNumbers.end());block.faceNumbers.assign(input.faceNumbers.begin(),input.faceNumbers.end());
    auto rule=[](const radia_hmatrix_cuda::HostVector<double>& rows,auto& out){
        if(rows.size()%4)throw std::invalid_argument("Reference rule rows require (xi0,xi1,xi2,weight)");
        for(std::size_t i=0;i<rows.size();i+=4)out.push_back({{rows[i],rows[i+1],rows[i+2]},rows[i+3]});};
    rule(input.tet,block.tet);rule(input.tri,block.tri);rule(input.tetLow,block.tetLow);rule(input.triLow,block.triLow);
    block.images=radia_hmatrix_cuda::flatImageRows(input.imageMasks,input.imageSigns,input.imageAngles);
    if(canonical)block.validateHex();else block.validate();return block;
}
}
void acaDiagnosticLeaf(const radia_hmatrix_cuda::HostVector<double>& diagonal,const radia_hmatrix_cuda::HostVector<double>& outer,double eps,int maxRank,int& rank,int& status,int& steps){
    const auto report=radia_hmatrix_cuda::acaDiagnosticLeaf(diagonal,outer,eps,maxRank);rank=report.rank;status=report.status;steps=report.steps;
}
bool newtonTrialDiagnostic(double trialAmplitude,double weight,double residual,double& currentEnergy,double& trialEnergy){
    using namespace radia_hmatrix_cuda;
    // The first point dominates the total. Change only the second point.
    const radia_hdiv_bh::MaterialInput input{2,2,{0,1,2,2,2,2,2},{0,1},{1.,1.},{0x1p60,weight}};
    const radia_hdiv_bh::Law law{{0.,1.,2.},{1.,0.,1.,0.,1.,3.,4.,2.},{0.,.75,6.},1.5,7.,4.875,1.};
    radia_hdiv_bh::MappedMaterial material(input,law);
    const HostVector<double> noDirection;
    currentEnergy=material.evaluate(HostVector<double>{.5,.5},noDirection).energy;
    Buffer<double> reference;
    reference.allocate(material.pointCount());
    material.savePointEnergy(reference.data,nullptr);
    trialEnergy=material.evaluate(HostVector<double>{.5,trialAmplitude},noDirection).energy;
    std::size_t scalarBytes=0;
    // With alpha=1 and decrement=10000, Armijo requires a decrease of 1.
    return assessNewtonTrial(material,reference.data,nullptr,trialEnergy,residual,1e-8,
        1.,10000.,0.,0.,scalarBytes)!=NewtonTrialDecision::reject;
}
std::size_t materialEnergyDiagnostic(const radia_hmatrix_cuda::HostVector<double>& energy,const radia_hmatrix_cuda::HostVector<double>& amplitude,double& sum,double& maximum){
    using namespace radia_hmatrix_cuda;
    if(energy.empty()||energy.size()!=amplitude.size())throw std::invalid_argument("Material energy diagnostic takes two matching nonempty vectors");
    const auto blocks=radia_hdiv_bh::materialEnergyReductionBlocks(energy.size());
    Buffer<double> e,a,partials,result;e.upload(energy);a.upload(amplitude);partials.allocate(3*blocks);result.allocate(2);
    radia_hdiv_bh::launchMaterialEnergyReduction(energy.size(),e.data,a.data,partials.data,result.data,nullptr);
    double out[2];check(cudaMemcpy(out,result.data,2*sizeof(double),cudaMemcpyDeviceToHost));sum=out[0];maximum=out[1];return blocks;
}
namespace {
// Entries of the two-stage HEX Gram in the powers of xi, from one dense leaf of the production kernel.
radia_hmatrix_cuda::HostVector<double> pairKernelEntries(const FlatInput& input,const radia_hmatrix_cuda::FlatBlock& block,
    const radia_hmatrix_cuda::HostVector<std::size_t>& rows,const radia_hmatrix_cuda::HostVector<std::size_t>& cols){
    using namespace radia_hmatrix_cuda;
    const std::size_t n=block.charges();
    if(n>4096)throw std::invalid_argument("Flat diagnostic entries of the pair kernel take at most 4096 charges");
    for(std::size_t i=0;i<rows.size();++i)if(rows[i]>=n||cols[i]>=n)throw std::invalid_argument("Flat diagnostic charge index out of range");
    HostVector<std::size_t> permutation(n);for(std::size_t i=0;i<n;++i)permutation[i]=i;
    HostVector<LeafInput> leaves;leaves.push_back(LeafInput{0,0,n,n,0,{},{},true});
    const auto plan=packLeaves(n,leaves,permutation,HostVector<double>(n,1.));
    FlatAcaOptions options;options.eps=1e-10;options.eta=1.;options.leafSize=1;options.maxRank=1;
    FlatAcaPartition whole;whole.elements=n;whole.permutation=permutation;whole.blocks.push_back({0,0,n,n,false,0,0});
    HexTwoStageOracle oracle(block,options,std::move(whole));oracle.compress();
    Buffer<double> matrix,scale;matrix.allocate(plan.coefficientCount);scale.allocate(n);
    oracle.fillDense(plan,matrix.data,nullptr,scale.data,nullptr);
    HostVector<double> g(n*n),s(n);
    check(cudaMemcpy(g.data(),matrix.data+plan.deferredDense[0].offset,n*n*sizeof(double),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(s.data(),scale.data,n*sizeof(double),cudaMemcpyDeviceToHost));
    std::map<std::pair<int,int>,std::vector<std::size_t>> hosts;
    for(std::size_t i=0;i<n;++i)hosts[{input.kind[i],input.host[i]}].push_back(i);
    HostVector<double> out(rows.size());
    for(std::size_t e=0;e<rows.size();++e){double sum=0.;
        for(auto c:hosts[{input.kind[rows[e]],input.host[rows[e]]}])for(auto d:hosts[{input.kind[cols[e]],input.host[cols[e]]}])
            sum+=hex_two_stage::recentre(&input.expo[3*rows[e]],&input.expo[3*c],.5)*hex_two_stage::recentre(&input.expo[3*cols[e]],&input.expo[3*d],.5)
                *g[c*n+d]*s[c]*s[d];
        out[e]=sum;}
    return out;
}
}
radia_hmatrix_cuda::HostVector<double> flatDiagnosticEntries(const FlatInput& input,const radia_hmatrix_cuda::HostVector<std::size_t>& rows,
    const radia_hmatrix_cuda::HostVector<std::size_t>& cols){
    if(input.host.empty())throw std::invalid_argument("Flat diagnostic entries require charges");
    const auto block=flatBlock(input);
    if(radia_hmatrix_cuda::HexTwoStageOracle::supports(block))return pairKernelEntries(input,block,rows,cols);
    return radia_hmatrix_cuda::flatDiagnosticEntries(block,rows,cols);
}
#ifdef RADIA_PYTHON_LATTICE_FFT
namespace {
using namespace radia_hmatrix_cuda;
constexpr int latticeChannels = 20;
constexpr int latticePairs = latticeChannels * (latticeChannels + 1) / 2;
constexpr int latticeThreads = 128;

void checkFft(cufftResult status, const char* operation)
{
    if (status != CUFFT_SUCCESS)
        throw std::runtime_error(std::string(operation) + ": cuFFT status " + std::to_string(status));
}

struct LatticeStream {
    cudaStream_t value = nullptr;
    ~LatticeStream() { if (value) cudaStreamDestroy(value); }
};

struct LatticePlan {
    cufftHandle value = 0;
    ~LatticePlan() { if (value) cufftDestroy(value); }

    std::size_t create(const std::array<int, 3>& dimensions, cufftType type)
    {
        checkFft(cufftCreate(&value), "create lattice plan");
        checkFft(cufftSetAutoAllocation(value, 0), "disable cuFFT allocation");
        std::size_t bytes = 0;
        checkFft(cufftMakePlan3d(value, dimensions[0], dimensions[1], dimensions[2], type, &bytes),
                 "plan lattice transform");
        return bytes;
    }
};

// Canonical hosts follow the Cartesian decoder and reference monomial order.
__global__ void latticeHosts(double* cells,double* faces,int* first,int* count,
                             int* hosts,int* expo,int width,int nx,int ny,int nz,double pitch)
{
    const int i=int(blockIdx.x*blockDim.x+threadIdx.x);
    if(i>=4*width)return;
    const int family=i/width,offset=i%width;
    const int d[3]={offset/(ny*nz),(offset/nz)%ny,offset%nz};
    const int dimensions[3]={nx,ny,nz};
    const int monomials=family==0?8:4,nodes=family==0?27:9;
    const int start=family==0?8*offset:8*width+4*(i-width);
    first[i]=start;count[i]=monomials;
    for(int a=0;a<monomials;++a){
        hosts[start+a]=i;
        expo[3*(start+a)]=a%2;
        expo[3*(start+a)+1]=(a/2)%2;
        expo[3*(start+a)+2]=family==0?a/4:0;
    }
    double* row=family==0?cells+81*std::size_t(offset):faces+27*std::size_t(i-width);
    for(int node=0;node<nodes;++node){
        int reference=node;
        for(int axis=0;axis<3;++axis){
            const int displacement=d[axis]<=dimensions[axis]/2?d[axis]:d[axis]-dimensions[axis];
            double local=0.;
            if(family==0||axis!=family-1){local=0.5*(reference%3);reference/=3;}
            row[3*node+axis]=-pitch*displacement+pitch*local;
        }
    }
}

__global__ void latticeWork(HexWork* work, std::size_t width,
                            int first, int second, int blockSize)
{
    const auto i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= width) return;
    const auto offset = std::size_t(2) * blockSize * i;
    work[2 * i] = {first, second + int(i), 0, offset};
    work[2 * i + 1] = {second + int(i), first, 0, offset + blockSize};
}

template<class Real>
__global__ void latticeCoefficient(const double* directed, Real* result, std::size_t width,
                                   int a, int b, int aCount, int bCount, const int* invalid)
{
    const auto i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= width) return;
    const auto stride = aCount * bCount;
    const double* block = directed + 2 * stride * i;
    const double value = 0.5 * (block[a * bCount + b] + block[stride + b * aCount + a]);
    result[i] = *invalid == 0 ? value : 0.;
}

__host__ __device__ int latticePair(int a, int b)
{
    return a * latticeChannels - a * (a + 1) / 2 + b;
}

template<class Real>
__global__ void latticeScatter(const LatticeWeight* weight, std::size_t size, std::size_t width,
                               int channel, const double* charges, Real* real)
{
    const auto i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < size && weight[i].channel == std::size_t(channel))
        atomicAdd(real + weight[i].index, Real(weight[i].value) * Real(charges[weight[i].charge]));
}

template<class Real>
__global__ void latticeGather(const LatticeWeight* weight, std::size_t size, std::size_t width,
                              int channel, const Real* real, double* output)
{
    const auto i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < size && weight[i].channel == std::size_t(channel))
        atomicAdd(output + weight[i].charge, double(Real(weight[i].value) * (real[weight[i].index] / Real(width))));
}

template<class Complex>
__global__ void latticeMultiply(std::size_t frequencies, const Complex* symbol,
                                const Complex* input, Complex* output)
{
    const auto i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= frequencies * latticeChannels) return;
    const int a = int(i / frequencies);
    const auto k = i % frequencies;
    Complex sum{};
    for (int b = 0; b < latticeChannels; ++b) {
        const int pair = a <= b ? latticePair(a, b) : latticePair(b, a);
        auto kernel = symbol[pair * frequencies + k];
        if (b < a) kernel.y = -kernel.y;
        const auto x = input[b * frequencies + k];
        sum.x += kernel.x * x.x - kernel.y * x.y;
        sum.y += kernel.x * x.y + kernel.y * x.x;
    }
    output[i] = sum;
}

class CudaLatticeChargeBase : public LatticeChargeOperator, public ResidentChargeAction {
public:
    virtual void bind(cudaStream_t target) = 0;
    virtual std::size_t size() const = 0;
    virtual bool hasCertification() const = 0;
};

template<class Real, class Complex>
class CudaLatticeCharge final : public CudaLatticeChargeBase {
    static constexpr bool single = std::is_same_v<Real, float>;

    static cufftResult forwardTransform(cufftHandle plan, Real* data, Complex* spectrum)
    {
        if constexpr (single) return cufftExecR2C(plan, data, spectrum);
        else return cufftExecD2Z(plan, data, spectrum);
    }

    static cufftResult inverseTransform(cufftHandle plan, Complex* spectrum, Real* data)
    {
        if constexpr (single) return cufftExecC2R(plan, spectrum, data);
        else return cufftExecZ2D(plan, spectrum, data);
    }

    LatticeStream stream;
    Buffer<unsigned char> workspace;
    LatticePlan forward, backward;
    Buffer<LatticeWeight> scatter;
    Buffer<Real> real;
    Buffer<double> charges, result;
    Buffer<Complex> symbol, input, output;
    std::vector<Transfer> ledger;
    std::mutex mutex;
    std::size_t width = 1, frequencies = 0, number;
    int device = 0;
    cudaStream_t attachedStream = nullptr;
    std::size_t persistentBytes = 0;
    std::shared_ptr<CudaLatticeChargeBase> certification;

    static unsigned blocks(std::size_t n)
    {
        return unsigned((n + latticeThreads - 1) / latticeThreads);
    }

public:
    CudaLatticeCharge(const FlatBlock& block, const std::array<int, 3>& dimensions,
                      double pitch, std::size_t count, const int* scatterIndices,
                      const double* scatterValues, std::size_t scatterSize, std::size_t budget,
                      std::shared_ptr<CudaLatticeChargeBase> reference = {})
        : number(count), certification(std::move(reference))
    {
        check(cudaGetDevice(&device));
        for (int n : dimensions) {
            if (n <= 0 || n % 2 == 0) throw std::invalid_argument("Invalid padded lattice dimensions");
            width = checkedProduct(width, std::size_t(n));
        }
        if (width > std::size_t(INT_MAX) / 20 || !number || !scatterSize ||
            !std::isfinite(pitch) || pitch <= 0)
            throw std::invalid_argument("Invalid canonical lattice HEX payload");
        frequencies = (width / dimensions[2]) * (dimensions[2] / 2 + 1);
        const auto complexBytes = checkedProduct((latticePairs + 2 * latticeChannels) * frequencies,
                                                 sizeof(Complex));
        auto base = flatSum(complexBytes, flatSum(checkedProduct(width, sizeof(Real)), checkedProduct(number, 2 * sizeof(double))));
        base = flatSum(base, checkedProduct(scatterSize, sizeof(LatticeWeight)));
        // The canonical HEX host tables include the native outer far quadrature.
        const auto nOut = block.ruleOut.size();
        const auto outPoints = checkedProduct(checkedProduct(nOut, nOut), nOut);
        auto staging = checkedProduct(width, flatSum(4096, checkedProduct(128, outPoints)));
        const auto nPair = std::max(block.rulePair.size(), block.rulePairAffine.size());
        const auto nNear = block.ruleNear.size();
        const auto stride = std::max({outPoints * 24, nPair * nPair * nPair * 28,
                                      std::size_t(hexGradedCoeff(1)) + nNear * nNear * nNear * 16});
        constexpr unsigned workers = 128;
        staging = flatSum(staging, checkedProduct(stride * workers, sizeof(double)));
        staging = flatSum(staging, checkedProduct(width, 128 * sizeof(double) + 2 * sizeof(HexWork)));

        const auto planned = flatSum(base, staging);
        if (planned > budget) throw std::runtime_error("Lattice FFT exceeds its setup byte budget");
        flatReserve(planned, "Lattice FFT exceeds the GPU reserve");
        check(cudaStreamCreateWithFlags(&stream.value, cudaStreamNonBlocking));
        const auto forwardBytes = forward.create(dimensions, single ? CUFFT_R2C : CUFFT_D2Z);
        const auto backwardBytes = backward.create(dimensions, single ? CUFFT_C2R : CUFFT_Z2D);
        const auto temporary = std::max(forwardBytes, backwardBytes);
        if (flatSum(planned, temporary) > budget)
            throw std::runtime_error("Lattice FFT plan workspace exceeds its setup byte budget");
        flatReserve(flatSum(planned, temporary), "Lattice FFT workspace exceeds the GPU reserve");
        workspace.allocate(temporary);
        persistentBytes = flatSum(base, temporary);
        for (auto handle : {forward.value, backward.value}) {
            checkFft(cufftSetStream(handle, stream.value), "bind lattice FFT stream");
            checkFft(cufftSetWorkArea(handle, workspace.data), "bind lattice FFT workspace");
        }
        scatter.allocate(scatterSize);
        constexpr std::size_t chunkSize = (std::size_t(1) << 20) / sizeof(LatticeWeight);
        HostVector<LatticeWeight> chunk(std::min(chunkSize,scatterSize));
        for(std::size_t offset=0;offset<scatterSize;offset+=chunk.size()){
            const auto length=std::min(chunk.size(),scatterSize-offset);
            for(std::size_t i=0;i<length;++i){
                const auto* indices=scatterIndices+3*(offset+i);
                const double weight=scatterValues[offset+i];
                if(indices[0]<0||indices[0]>=latticeChannels||indices[1]<0||
                   std::size_t(indices[1])>=number||indices[2]<0||
                   std::size_t(indices[2])>=width||!std::isfinite(weight))
                    throw std::invalid_argument("Invalid lattice scatter term");
                chunk[i]={std::size_t(indices[0]),std::size_t(indices[1]),std::size_t(indices[2]),weight};
            }
            scatter.uploadChunk(chunk.data(),offset,length);
        }
        ledger.push_back({"lattice_scatter", "H2D", scatterSize * sizeof(LatticeWeight)});
        real.allocate(width);
        charges.allocate(number);
        result.allocate(number);
        symbol.allocate(latticePairs * frequencies);
        input.allocate(latticeChannels * frequencies);
        output.allocate(latticeChannels * frequencies);

        HexPrepared prepared;
        std::size_t launches = 0;
        int invalid = 0;
        auto record = [this](const char* payload, const char* direction, std::size_t bytes) {
            ledger.push_back({payload, direction, bytes});
        };
        prepared.cells.allocate(81*width);prepared.faces.allocate(81*width);
        prepared.first.allocate(4*width);prepared.count.allocate(4*width);
        prepared.chargeHost.allocate(20*width);prepared.exponents.allocate(60*width);
        prepared.invalid.upload(HostVector<int>{0});record("hex_invalid_flag","H2D",sizeof(int));
        latticeHosts<<<blocks(4*width),latticeThreads,0,stream.value>>>(
            prepared.cells.data,prepared.faces.data,prepared.first.data,prepared.count.data,
            prepared.chargeHost.data,prepared.exponents.data,int(width),
            dimensions[0],dimensions[1],dimensions[2],pitch);
        check(cudaGetLastError());++launches;
        prepared.finishHosts(block,width,3*width,stream.value,record,launches,invalid);
        Buffer<HexWork> work;
        Buffer<double> directed, scratch;
        work.allocate(2 * width);
        directed.allocate(128 * width);
        scratch.allocate(workers * stride);
        const int starts[] = {0, 8, 12, 16, 20};
        for (int familyA = 0; familyA < 4; ++familyA) {
            const int aCount = starts[familyA + 1] - starts[familyA];
            for (int familyB = familyA; familyB < 4; ++familyB) {
                const int bCount = starts[familyB + 1] - starts[familyB];
                latticeWork<<<blocks(width), latticeThreads, 0, stream.value>>>(
                    work.data, width, int(familyA * width), int(familyB * width), aCount * bCount);
                check(cudaGetLastError());
                hexBlocks<<<workers, hexThreads, 0, stream.value>>>(
                    prepared.d, work.data, 0, 2 * width, scratch.data, stride,
                    directed.data, prepared.invalid.data, nullptr);
                check(cudaGetLastError());
                for (int a = 0; a < aCount; ++a) {
                    for (int b = familyA == familyB ? a : 0; b < bCount; ++b) {
                        latticeCoefficient<<<blocks(width), latticeThreads, 0, stream.value>>>(
                            directed.data, real.data, width, a, b, aCount, bCount, prepared.invalid.data);
                        check(cudaGetLastError());
                        const auto pair = latticePair(starts[familyA] + a, starts[familyB] + b);
                        checkFft(forwardTransform(forward.value, real.data, symbol.data + pair * frequencies),
                                 "transform lattice coefficient");
                    }
                }
                if (prepared.flag(stream.value, record, "lattice_generator_status"))
                    throw std::runtime_error("CUDA HEX quadrature failed while generating the lattice symbol");
            }
        }
    }

    HostVector<double> apply(const HostVector<double>& x) override
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (attachedStream) throw std::logic_error("Lattice FFT belongs to a resident solve");
        int current = -1;
        check(cudaGetDevice(&current));
        if (current != device) throw std::runtime_error("Lattice FFT belongs to another CUDA device");
        if (x.size() != number || !std::all_of(x.begin(), x.end(), [](double v) { return std::isfinite(v); }))
            throw std::invalid_argument("Invalid lattice charge vector");
        HostVector<double> y(number);
        const auto bytes = number * sizeof(double);
        check(cudaMemcpyAsync(charges.data, x.data(), bytes, cudaMemcpyHostToDevice, stream.value));
        check(cudaMemsetAsync(result.data, 0, bytes, stream.value));
        add(charges.data, result.data, stream.value);
        check(cudaMemcpyAsync(y.data(), result.data, bytes, cudaMemcpyDeviceToHost, stream.value));
        check(cudaStreamSynchronize(stream.value));
        return y;
    }

    void bind(cudaStream_t target) override
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (!target || attachedStream) throw std::logic_error("Lattice FFT already attached");
        int current = -1;
        check(cudaGetDevice(&current));
        if (current != device) throw std::runtime_error("Lattice FFT belongs to another CUDA device");
        if (certification) certification->bind(target);
        attachedStream = target;
        for (auto handle : {forward.value, backward.value})
            checkFft(cufftSetStream(handle, target), "bind resident lattice FFT stream");
    }

    void add(const double* x, double* y, cudaStream_t execution) override
    {
        if (execution != (attachedStream ? attachedStream : stream.value))
            throw std::logic_error("Lattice FFT stream mismatch");
        for (int a = 0; a < latticeChannels; ++a) {
            check(cudaMemsetAsync(real.data, 0, width * sizeof(Real), execution));
            latticeScatter<<<blocks(scatter.size), latticeThreads, 0, execution>>>(
                scatter.data, scatter.size, width, a, x, real.data);
            check(cudaGetLastError());
            checkFft(forwardTransform(forward.value, real.data, input.data + a * frequencies),
                     "transform lattice charges");
        }
        latticeMultiply<<<blocks(latticeChannels * frequencies), latticeThreads, 0, execution>>>(
            frequencies, symbol.data, input.data, output.data);
        check(cudaGetLastError());
        for (int a = 0; a < latticeChannels; ++a) {
            checkFft(inverseTransform(backward.value, output.data + a * frequencies, real.data),
                     "inverse lattice transform");
            latticeGather<<<blocks(scatter.size), latticeThreads, 0, execution>>>(
                scatter.data, scatter.size, width, a, real.data, y);
            check(cudaGetLastError());
        }
    }

    void addCertified(const double* x, double* y, cudaStream_t execution) override
    {
        if (certification) certification->add(x, y, execution);
        else add(x, y, execution);
    }

    std::size_t deviceBytes() const override
    {
        return persistentBytes + (certification ? certification->deviceBytes() : 0);
    }
    std::size_t size() const override { return number; }
    bool hasCertification() const override { return !single || bool(certification); }
    std::vector<Transfer> transfers() const override
    {
        auto result = ledger;
        if (certification) {
            const auto reference = certification->transfers();
            result.insert(result.end(), reference.begin(), reference.end());
        }
        return result;
    }
};
}

std::shared_ptr<LatticeChargeOperator> createLatticeCharge(
    const FlatInput& input, const std::array<int, 3>& dimensions, double pitch,
    std::size_t count, const int* scatterIndices, const double* scatterValues,
    std::size_t scatterSize, std::size_t budget, bool singlePrecision, bool certify)
{
    const auto block = flatBlock(input, true);
    if (singlePrecision) {
        std::shared_ptr<CudaLatticeChargeBase> reference;
        if (certify) {
            reference = std::make_shared<CudaLatticeCharge<double, cufftDoubleComplex>>(
                block, dimensions, pitch, count, scatterIndices, scatterValues, scatterSize, budget);
            budget -= reference->deviceBytes();
        }
        return std::make_shared<CudaLatticeCharge<float, cufftComplex>>(
            block, dimensions, pitch, count, scatterIndices, scatterValues, scatterSize, budget,
            std::move(reference));
    }
    return std::make_shared<CudaLatticeCharge<double, cufftDoubleComplex>>(
        block, dimensions, pitch, count, scatterIndices, scatterValues, scatterSize, budget);
}
#endif

std::shared_ptr<DeviceOperator> createFlat(const FlatInput& input,const ChargeMapInput& charges,
    const PointFmmActionInput* fmm,std::shared_ptr<LatticeChargeOperator> lattice) {
    const auto n=input.host.size();
    if(!n||!charges.dofs)throw std::invalid_argument("Unsupported bounded flat HDiv resident dimensions");
    const auto block=flatBlock(input);radia_hdiv_bh::validateFlatChargeMap(input,charges);
    if(lattice){
#ifdef RADIA_PYTHON_LATTICE_FFT
        auto action=std::dynamic_pointer_cast<CudaLatticeChargeBase>(lattice);
        if(!action||action->size()!=n||input.compression!="dense"||input.family!="hex"||
           !block.images.empty()||charges.periodicTrace||fmm)
            throw std::invalid_argument("Resident lattice FFT requires a matching direct HEX charge map");
        if (!action->hasCertification())
            throw std::invalid_argument("Resident FP32 lattice FFT requires FP64 residual certification");
        return std::allocate_shared<Operator>(
            radia_hmatrix_cuda::HostFaultAllocator<Operator>("python.operator-owner"),input,charges,std::move(action));
#else
        throw std::invalid_argument("Resident lattice FFT is unavailable in this build");
#endif
    }
    const bool useFmm=input.compression=="fmm";
    if(useFmm!=(fmm&&fmm->plan)|| (useFmm&&(!block.hex||!block.hostTypes.empty()||!block.images.empty()||charges.periodicTrace)))
        throw std::invalid_argument("The experimental point FMM requires an explicit prepared direct HEX plan");
    const auto budget=chargeBudget(block,input,charges,input.compression=="aca"||input.compression=="hca"||useFmm);
    const auto owner=radia_hmatrix_cuda::HostFaultAllocator<Operator>("python.operator-owner");
    if(input.compression=="dense"){
        if(input.acaEps!=0||input.acaEta!=0||input.acaLeafSize||input.acaMaxRank||input.acaRankCapDense)
            throw std::invalid_argument("Dense flat Gram takes no ACA parameters");
        // One deferred dense leaf: device storage is allocated, never uploaded.
        radia_hmatrix_cuda::HostVector<LeafInput> leaves;leaves.push_back(LeafInput{0,0,n,n,0,{},{},true});
        radia_hmatrix_cuda::HostVector<std::size_t> permutation(n);for(std::size_t i=0;i<n;++i)permutation[i]=i;
        auto plan=radia_hmatrix_cuda::packLeaves(n,leaves,permutation,radia_hmatrix_cuda::HostVector<double>(n,1.));
        if(radia_hmatrix_cuda::HexTwoStageOracle::supports(block)){
            // One near leaf; the ACA options are unused.
            radia_hmatrix_cuda::FlatAcaOptions options;options.eps=1e-10;options.eta=1.;options.leafSize=1;options.maxRank=1;
            radia_hmatrix_cuda::FlatAcaPartition whole;whole.elements=n;whole.permutation=permutation;whole.blocks.push_back({0,0,n,n,false,0,0});
            radia_hmatrix_cuda::HexTwoStageOracle oracle(block,options,std::move(whole));oracle.compress();
            return std::allocate_shared<Operator>(owner,plan,oracle,true,input,charges,budget);
        }
        radia_hmatrix_cuda::FlatGramOracle oracle(block);
        return std::allocate_shared<Operator>(owner,plan,oracle,false,input,charges,budget);
    }
    if(input.compression=="aca"||input.compression=="hca"||useFmm){
        radia_hmatrix_cuda::FlatAcaOptions options;options.eps=input.acaEps;options.eta=input.acaEta;
        options.leafSize=input.acaLeafSize;options.maxRank=input.acaMaxRank;options.rankCapDense=input.acaRankCapDense;options.expansionOrder=input.acaExpansionOrder;
        // Ranks are known only after device compression; they size the plan.
        auto shared=input.compression=="aca"
            ?radia_hmatrix_cuda::sharedAcaPartition(n,input.acaPermutation,input.acaBlocks)
            :radia_hmatrix_cuda::FlatAcaPartition{};
        const auto materialize=[&](auto& oracle){
        oracle.compress(useFmm);
        auto plan=radia_hmatrix_cuda::packLeaves(n,oracle.template leaves<LeafInput>(),oracle.permutation(),radia_hmatrix_cuda::HostVector<double>(n,1.));
        if constexpr(std::is_same_v<std::decay_t<decltype(oracle)>,radia_hmatrix_cuda::FlatAcaOracle>){
            if(input.fp32Pairs && input.compression=="aca" && (input.family=="affine-tet" || input.family=="curved-tet"))
                oracle.borrowFactors(plan);
        }
        auto result=std::allocate_shared<Operator>(owner,plan,oracle,true,input,charges,budget);
        if(useFmm)result->setPointFmm(*fmm,input,n);
        const auto& s=oracle.stats;
        result->record.structuredHexReuse=s.structuredHexReuse;
        result->record.hexReusedDirections=s.hexReusedDirections;
        result->record.hexAcaSpecializedLeaves=s.hexAcaSpecializedLeaves;
        result->record.counters={{"elements",s.elements},{"clusters",s.clusters},{"dense_leaves",s.denseLeaves},
            {"lowrank_leaves",s.lowrankLeaves},{"admissible_blocks",s.admissibleBlocks},{"rank_cap_promotions",s.rankCapPromotions},
            {"storage_promotions",s.storagePromotions},{"zero_rank_leaves",s.zeroRankLeaves},{"rank_sum",s.rankSum},{"max_rank",s.maxRank},{"aca_steps",s.steps},
            {"aca_batches",s.batches},{"factor_coefficients",s.factorCoefficients},{"dense_coefficients",s.denseCoefficients},
            {"far_pairs",s.farPairs},{"mid_pairs",s.midPairs},{"graded_pairs",s.gradedPairs},{"far_microseconds",s.farMicroseconds},
            {"mid_microseconds",s.midMicroseconds},{"graded_microseconds",s.gradedMicroseconds},{"aca_microseconds",s.acaMicroseconds},{"dense_microseconds",s.denseMicroseconds}};
        if(options.expansionOrder){result->record.counters.push_back({"expansion_order",s.expansionOrder});result->record.counters.push_back({"kernel_rank_sum",s.kernelRankSum});
            result->record.counters.push_back({"moment_coefficients",s.momentCoefficients});result->record.counters.push_back({"moment_microseconds",s.momentMicroseconds});}
        return result;
        };
        // Pure HEX in BDM2, or in BDM1 with FP32: the pair kernel shared with the CPU and the two-stage far leaves.
        if(input.compression=="aca"&&radia_hmatrix_cuda::HexTwoStageOracle::supports(block)){
            radia_hmatrix_cuda::HexTwoStageOracle oracle(block,options,std::move(shared));
            auto result=materialize(oracle);
            result->record.counters.push_back({"kernel_rank_sum",oracle.stats.kernelRankSum});
            result->record.counters.push_back({"coefficient_bytes",result->coefficientBytes()});
            result->record.counters.push_back({"tiled",result->tiled()});
            return result;
        }
        if(block.fp32Pairs&&block.hex&&block.hostTypes.empty())
            throw std::invalid_argument("FP32 on a pure HEX mesh requires gram_compression 'aca' or 'dense'");
        radia_hmatrix_cuda::FlatAcaOracle oracle(block,options,std::move(shared));
        auto result=materialize(oracle);
        if(input.compression=="aca"&&!block.hex){
            result->record.counters.push_back({"coefficient_bytes",result->coefficientBytes()});
            result->record.counters.push_back({"tiled",result->tiled()});
        }
        return result;
    }
    throw std::invalid_argument("Flat charge Gram compression must be explicit 'dense', 'aca' or 'hca'");
}
std::shared_ptr<DeviceOperator> createAnalyticGram(const radia_hmatrix_cuda::HostVector<double>& cells,const radia_hmatrix_cuda::HostVector<double>& faces){
    using namespace radia_hmatrix_cuda;
    const auto block=analyticSources(cells,faces);const auto n=block.sources.size();
    Leaf leaf{0,0,n,n,0};leaf.deferred=true;
    HostVector<std::size_t> permutation(n);for(std::size_t i=0;i<n;++i)permutation[i]=i;
    const auto plan=pack(n,{leaf},permutation,HostVector<double>(n,1.));
    return std::allocate_shared<Operator>(HostFaultAllocator<Operator>("python.operator-owner"),plan,block);
}
} // namespace radia_hdiv_python

radia_hdiv_bh::Samples radia_hdiv_bh::evaluate(const Law& law,const radia_hmatrix_cuda::HostVector<double>& a){return evaluateInverseBH(law,a);}

namespace radia_hdiv_bh {
namespace {
std::atomic<unsigned> liveMaterialOwners{0};
class MaterialOwner final:public MaterialOperator {
    std::mutex mutex;radia_hmatrix_cuda::HostUnique<MappedMaterial> context;bool counted=false;
public:
    template<class Input>MaterialOwner(const Input& input,const Law& law){
        if(liveMaterialOwners.fetch_add(1)>=2){--liveMaterialOwners;throw std::invalid_argument("Material context count budget exceeded");}
        try{context=radia_hmatrix_cuda::makeHostUnique<MappedMaterial>("python.material-object",input,law);counted=true;}catch(...){--liveMaterialOwners;throw;}
    }
    ~MaterialOwner()override{close();}
    MaterialEvaluation evaluate(const radia_hmatrix_cuda::HostVector<double>& x,const radia_hmatrix_cuda::HostVector<double>& d)override{
        std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->evaluate(x,d);
    }
    BoundaryVector<double> pointWeights() override {
        std::lock_guard<std::mutex> lock(mutex);
        if(!context)throw std::invalid_argument("Material context is closed");
        return context->pointWeights();
    }
    MaterialEvaluation stageResponse(const BoundaryVector<double>& shifted,const BoundaryVector<double>& over,
        double limit,double penalty,bool capOnly) override {
        std::lock_guard<std::mutex> lock(mutex);
        if (!context) throw std::invalid_argument("Material context is closed");
        return context->stageResponse(shifted,over,limit,penalty,capOnly);
    }
    std::size_t assembleTangent() override {
        std::lock_guard<std::mutex> lock(mutex);
        if (!context) throw std::invalid_argument("Material context is closed");
        return context->freezeDevice(nullptr);
    }
    MaterialEvaluation linearize(const radia_hmatrix_cuda::HostVector<double>& x)override{std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->linearize(x);}
    radia_hmatrix_cuda::HostVector<double> tangent(const radia_hmatrix_cuda::HostVector<double>& d,std::size_t epoch)override{std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->tangentAction(d,epoch);}
    // The reference mass is the context's device-built M; no host mass crosses.
    radia_hdiv_python::NewtonResult solve(radia_hmatrix_cuda::Resident& op,const radia_hmatrix_cuda::HostVector<double>& rhs,const radia_hmatrix_cuda::HostVector<double>& initial,const radia_hdiv_python::NewtonOptions& options){
        std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");
        return radia_hmatrix_cuda::solveNonlinearMaterial(op,*context,rhs,initial,options);
    }
    radia_hdiv_python::LinearResult adjoint(radia_hmatrix_cuda::Resident& op,
        const radia_hmatrix_cuda::HostVector<double>& state,const radia_hmatrix_cuda::HostVector<double>& rhs,
        const radia_hdiv_python::LinearOptions& options){
        using namespace radia_hmatrix_cuda;
        std::lock_guard<std::mutex> lock(mutex);
        if(!context||state.size()!=op.dimension()||state.size()!=context->dofs()||
           options.preconditioner<0||options.preconditioner>3||(options.preconditioner==3&&!op.patches))
            throw std::invalid_argument("Invalid prepared adjoint configuration");
        for(double value:state)if(!std::isfinite(value))throw std::invalid_argument("Nonfinite adjoint state");
        Buffer<double> fixed;fixed.upload(state);
        const auto stream=op.executionStream();
        context->evaluateDevice(fixed.data,nullptr,stream);
        const auto epoch=context->freezeDevice(stream);
        auto tangent=[&](const double* x,double* y,cudaStream_t actionStream){
            context->applyFrozenDevice(x,y,actionStream,epoch);
        };
        const bool patch=options.preconditioner==3,chebyshev=options.preconditioner==1||options.preconditioner==2;
        if(patch)context->factorPatches(*op.patches,stream,epoch);
        const auto result=solveMaterialOperand(op,context->massOperand(),rhs,1.,options.tolerance,options.maximumIterations,
            nullptr,false,options.preconditioner==2,chebyshev,options.degree,options.lowerFraction,tangent,
            nullptr,nullptr,true,patch?op.patches.get():nullptr);
        radia_hdiv_python::LinearResult out;
        out.x.assign(result.x.begin(),result.x.end());
        out.iterations=result.iterations;
        out.relativeResidual=result.relativeResidual;
        out.ownedBytes=result.ownedBytes+checkedProduct(state.size(),sizeof(double));
        out.graphLaunches=result.preconditionerGraphLaunches;
        return out;
    }
    // Newton step on the last assembled tangents; `vertices` holds the cap at a second rule.
    radia_hdiv_python::LinearResult stageStep(radia_hmatrix_cuda::Resident& op,MaterialOwner* vertices,
        const BoundaryVector<double>& rhs,const radia_hdiv_python::LinearOptions& options){
        using namespace radia_hmatrix_cuda;
        if(vertices==this)throw std::invalid_argument("The vertex rule needs its own material context");
        std::unique_lock<std::mutex> volumeLock(mutex,std::defer_lock),vertexLock;
        if(vertices){vertexLock=std::unique_lock<std::mutex>(vertices->mutex,std::defer_lock);std::lock(volumeLock,vertexLock);}
        else volumeLock.lock();
        if(!context||(vertices&&!vertices->context))throw std::invalid_argument("Material context is closed");
        const auto stream=op.executionStream();
        const auto mass=context->massOperand();
        const auto epoch=context->assembledTangentEpoch(),vertexEpoch=vertices?vertices->context->assembledTangentEpoch():0;
        Buffer<double> partial;if(vertices)partial.allocate(mass.n);
        const std::function<void(const double*,double*,cudaStream_t)> action=[&](const double* x,double* y,cudaStream_t s){
            context->applyAssembledTangent(x,y,s,epoch);
            if(vertices){
                vertices->context->applyAssembledTangent(x,partial.data,s,vertexEpoch);
                materialSum<<<unsigned((mass.n+255)/256),256,0,s>>>(mass.n,1.,partial.data,y);
                check(cudaGetLastError());
            }
        };
        const bool patch=options.preconditioner==3,chebyshev=options.preconditioner==1||options.preconditioner==2;
        if(patch){
            if(!op.patches)throw std::invalid_argument("Patch preconditioning requires prepared patches");
            context->factorPatches(*op.patches,stream,epoch,vertices?vertices->context.get():nullptr,vertexEpoch);
        }
        const auto result=solveMaterialOperand(op,mass,rhs,1.,options.tolerance,options.maximumIterations,
            nullptr,false,options.preconditioner==2,chebyshev,options.degree,
            options.lowerFraction,action,nullptr,nullptr,true,patch?op.patches.get():nullptr);
        radia_hdiv_python::LinearResult out;
        out.x.assign(result.x.begin(),result.x.end());
        out.iterations=result.iterations;
        out.relativeResidual=result.relativeResidual;
        out.ownedBytes=result.ownedBytes+partial.size*sizeof(double);
        out.graphLaunches=result.preconditionerGraphLaunches;
        return out;
    }
    MaterialStats stats()override{std::lock_guard<std::mutex> lock(mutex);if(context)return context->stats();MaterialStats out;out.closed=true;return out;}
    std::string route()override{std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->route();}
    radia_hmatrix_cuda::HostVector<LedgerRow> transfers()override{std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->transfers();}
    MaterialFootprint footprint()override{std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->footprint();}
    MassAction massAction(const radia_hmatrix_cuda::HostVector<double>& x)override{std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->massAction(x);}
    radia_hmatrix_cuda::HostVector<double> evaluationAction(const radia_hmatrix_cuda::HostVector<double>& x,bool transpose)override{std::lock_guard<std::mutex> lock(mutex);if(!context)throw std::invalid_argument("Material context is closed");return context->evaluationAction(x,transpose);}
    void close()override{
        std::lock_guard<std::mutex> lock(mutex);
        context.reset();
        if(counted){--liveMaterialOwners;counted=false;}
    }
};
}
namespace {
std::atomic<unsigned> liveMassOwners{0};
// The same device builder as the material context; its evaluation tables and
// point measures are released after the build, only M and its diagonal stay.
class MassOwner final:public MassOperator {
    std::mutex mutex;radia_hmatrix_cuda::HostUnique<radia_hmatrix_cuda::DeviceMap> M;radia_hmatrix_cuda::HostUnique<radia_hmatrix_cuda::Buffer<double>> diagonal;
    std::size_t nd=0,nonzeros=0,massBytes=0;double bound=0;bool counted=false;std::string routeName;
    radia_hmatrix_cuda::HostVector<LedgerRow> ledger;MaterialFootprint bytes;int device=0;
    void live(){if(!M)throw std::invalid_argument("Mass context is closed");int current;radia_hmatrix_cuda::check(cudaGetDevice(&current));if(current!=device)throw std::runtime_error("Mass context belongs to another GPU");}
public:
    explicit MassOwner(const FlatEvaluationGroups& input){
        using namespace radia_hmatrix_cuda;
        if(liveMassOwners.fetch_add(1)>=2){--liveMassOwners;throw std::invalid_argument("Mass context count budget exceeded");}
        counted=true;
        try{
            validateFlatEvaluation(input);FlatEvaluationBudget budget;requireFlatEvaluationDevice(input,0,budget);
            check(cudaGetDevice(&device));nd=input[0].dofs;routeName="device-"+flatEvaluationFamily(input)+"-mass";
            auto map=makeHostUnique<DeviceMap>("python.mass-map");auto diag=makeHostUnique<Buffer<double>>("python.mass-diagonal");
            {FlatEvaluationOperator flat;Buffer<double> weights;FlatEvaluationBuilder builder;
                builder.build(input,flat,weights,*map,*diag);
                nonzeros=builder.massNonzeros;bound=builder.massBound;
                bytes.transient=builder.transientBytes+flat.bytes()+weights.size*sizeof(double);
                for(const auto& t:builder.transfers)ledger.push_back({t.payload,t.direction,t.bytes});}
            massBytes=(nd+1+nonzeros)*sizeof(std::size_t)+(nonzeros+nd)*sizeof(double);bytes.persistent=massBytes;
            M=std::move(map);diagonal=std::move(diag);
        }catch(...){--liveMassOwners;counted=false;throw;}
    }
    ~MassOwner()override{close();}
    radia_hmatrix_cuda::MassOperand operand(){live();return {M.get(),diagonal->data,bound,nd,massBytes,true};}
    std::mutex& guard(){return mutex;}
    MassAction massAction(const radia_hmatrix_cuda::HostVector<double>& x)override{
        using namespace radia_hmatrix_cuda;std::lock_guard<std::mutex> lock(mutex);live();
        if(x.size()!=nd)throw std::invalid_argument("Reference mass action dimension mismatch");
        for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite reference mass input");
        Buffer<double> in,out;in.upload(x);out.allocate(nd);M->apply(in.data,out.data,nullptr);check(cudaDeviceSynchronize());
        MassAction result;result.y.resize(nd);check(cudaMemcpy(result.y.data(),out.data,nd*sizeof(double),cudaMemcpyDeviceToHost));
        result.nonzeros=nonzeros;result.bound=bound;return result;
    }
    radia_hmatrix_cuda::HostVector<LedgerRow> transfers()override{std::lock_guard<std::mutex> lock(mutex);live();return ledger;}
    MaterialFootprint footprint()override{std::lock_guard<std::mutex> lock(mutex);live();return bytes;}
    std::size_t dofs()override{std::lock_guard<std::mutex> lock(mutex);return nd;}
    bool closed()override{std::lock_guard<std::mutex> lock(mutex);return !M;}
    std::string route()override{std::lock_guard<std::mutex> lock(mutex);return routeName;}
    void close()override{std::lock_guard<std::mutex> lock(mutex);diagonal.reset();M.reset();if(counted){--liveMassOwners;counted=false;}}
};
}
std::shared_ptr<MassOperator> createFlatMass(const FlatEvaluationGroups& input){return std::allocate_shared<MassOwner>(radia_hmatrix_cuda::HostFaultAllocator<MassOwner>("python.mass-owner"),input);}
std::shared_ptr<MaterialOperator> createFlatMaterial(const FlatEvaluationGroups& input,const Law& law){return std::allocate_shared<MaterialOwner>(radia_hmatrix_cuda::HostFaultAllocator<MaterialOwner>("python.material-owner"),input,law);}
FlatEvaluationBudget validateFlatEvaluationScope(const FlatEvaluationGroups& input){validateFlatEvaluation(input);return flatEvaluationBudget(input,0);}
}

radia_hdiv_python::NewtonResult radia_hdiv_python::nonlinearBridge(radia_hmatrix_cuda::Resident& op,radia_hdiv_bh::MaterialOperator& material,const radia_hmatrix_cuda::HostVector<double>& rhs,const radia_hmatrix_cuda::HostVector<double>& initial,const NewtonOptions& options){
    auto* owner=dynamic_cast<radia_hdiv_bh::MaterialOwner*>(&material);if(!owner)throw std::invalid_argument("Material owner ABI mismatch");return owner->solve(op,rhs,initial,options);
}
radia_hdiv_python::LinearResult radia_hdiv_python::stageStepBridge(radia_hmatrix_cuda::Resident& op,
    radia_hdiv_bh::MaterialOperator& material,radia_hdiv_bh::MaterialOperator* vertices,
    const radia_hmatrix_cuda::HostVector<double>& rhs,const LinearOptions& options){
    auto* volume=dynamic_cast<radia_hdiv_bh::MaterialOwner*>(&material);
    auto* site=dynamic_cast<radia_hdiv_bh::MaterialOwner*>(vertices);
    if(!volume||(vertices&&!site))throw std::invalid_argument("Invalid proximal stage contexts");
    return volume->stageStep(op,site,rhs,options);
}
radia_hdiv_python::LinearResult radia_hdiv_python::adjointBridge(radia_hmatrix_cuda::Resident& op,
    radia_hdiv_bh::MaterialOperator& material,const radia_hmatrix_cuda::HostVector<double>& state,
    const radia_hmatrix_cuda::HostVector<double>& rhs,const LinearOptions& options){
    auto* owner=dynamic_cast<radia_hdiv_bh::MaterialOwner*>(&material);
    if(!owner)throw std::invalid_argument("Material owner ABI mismatch");
    return owner->adjoint(op,state,rhs,options);
}
radia_hdiv_python::LinearResult radia_hdiv_python::linearBridge(radia_hmatrix_cuda::Resident& op,radia_hdiv_bh::MassOperator& mass,const radia_hmatrix_cuda::HostVector<double>& rhs,const LinearOptions& options){
    auto* owner=dynamic_cast<radia_hdiv_bh::MassOwner*>(&mass);if(!owner)throw std::invalid_argument("Mass owner ABI mismatch");
    if(options.preconditioner<0||options.preconditioner>6)throw std::invalid_argument("Unsupported material preconditioner");
    std::lock_guard<std::mutex> lock(owner->guard());
    const auto solution=radia_hmatrix_cuda::solveLinearMaterial(op,owner->operand(),rhs,options.invChi,options.tolerance,options.maximumIterations,
        radia_hmatrix_cuda::MassPreconditioner(options.preconditioner),options.degree,options.lowerFraction);
    LinearResult out;out.x.assign(solution.x.begin(),solution.x.end());out.iterations=solution.iterations;
    out.relativeResidual=solution.relativeResidual;out.ownedBytes=solution.ownedBytes;out.graphLaunches=solution.preconditionerGraphLaunches;return out;
}
