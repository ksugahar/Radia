// Shared mapped material energy, gradient and exact Hessian-vector action.
// NGSolve supplies E and quadrature; no FE semantics or dense tangent fallback.
#pragma once
#include "hmatrix_inverse_bh.cuh"
#include "hdiv_flat_evaluation.cuh"
#include "hdiv_patch_preconditioner.cuh"
#include "rad_planar_energy.h"
namespace radia_hdiv_bh {
__global__ void materialAmplitudes(std::size_t n,const double* v,double* a){
    const auto q=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(q<n)a[q]=hypot(hypot(v[q],v[n+q]),v[2*n+q]);
}
__global__ void materialPointFields(std::size_t n,const double* v,const double* dv,const double* a,
    const double* law,const double* weights,double* field,double* action,double* energy,int* invalid){
    const auto q=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(q>=n)return;
    const double sec=law[q],dif=law[n+q],w=weights[q];
    if(!isfinite(sec)||!isfinite(dif)||!isfinite(law[2*n+q])||sec<=0||dif<=0){atomicExch(invalid,1);return;}
    double direction[3];for(int c=0;c<3;++c)direction[c]=a[q]>0?v[c*n+q]/a[q]:0.;
    radia_hmatrix_cuda::CompensatedDeviceSum dot;if(dv)for(int c=0;c<3;++c)dot.addProduct(direction[c],dv[c*n+q]);
    for(int c=0;c<3;++c){field[c*n+q]=w*sec*v[c*n+q];if(dv)action[c*n+q]=w*(sec*dv[c*n+q]+(dif-sec)*direction[c]*dot.get());}
    energy[q]=w*law[2*n+q];
}
__global__ void conePointFields(std::size_t count, const double* state, const double* direction,
    const double* slack, const double* weights, double cap, double barrier,
    double* force, double* action, double* energy, int* invalid)
{
    const auto q = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (q >= count) return;
    const double value[3] = {state[q], state[count+q], state[2*count+q]};
    double tensor[9], logSlack;
    const double factor = radia_planar_energy::HDivConePoint(
        value, cap, slack[q], barrier, tensor, logSlack);
    const double weight = weights[q];
    energy[q] = -(weight * logSlack);
    if (!isfinite(energy[q]) || !isfinite(factor)) atomicExch(invalid, 1);
    for (int row = 0; row < 3; ++row) {
        force[row*count+q] = weight * factor * value[row];
        if (!isfinite(force[row*count+q])) atomicExch(invalid, 1);
        if (direction) {
            double applied = 0.;
            for (int column = 0; column < 3; ++column)
                applied += tensor[3*row+column] * direction[column*count+q];
            action[row*count+q] = weight * applied;
            if (!isfinite(action[row*count+q])) atomicExch(invalid, 1);
        }
    }
}

// Fixed-order compensated material energy and maximum amplitude. The partition is a
// function of the point count only (materialEnergyReductionBlocks), never of the device:
// each thread keeps a Neumaier pair over its strided points, pairs merge by TwoSum in a
// fixed tree, and one block merges the block partials in index order. The result is
// identical on every device; the maximum starts at 0 and uses fmax like the serial loop.
__device__ inline void energyMerge(double& s,double& c,double s2,double c2){
    const double t=s+s2;const double e=fabs(s)>=fabs(s2)?(s-t)+s2:(s2-t)+s;s=t;c=(c+c2)+e;
}
__device__ inline void energyTree(double s,double c,double m,double* ss,double* sc,double* sm){
    const int t=threadIdx.x;ss[t]=s;sc[t]=c;sm[t]=m;__syncthreads();
    for(int k=int(materialEnergyThreads)/2;k>0;k>>=1){
        if(t<k){double a=ss[t],b=sc[t];energyMerge(a,b,ss[t+k],sc[t+k]);ss[t]=a;sc[t]=b;sm[t]=fmax(sm[t],sm[t+k]);}
        __syncthreads();}
}
__global__ void __launch_bounds__(materialEnergyThreads) materialEnergyPartials(std::size_t n,const double* energy,const double* amplitude,double* partials){
    __shared__ double ss[materialEnergyThreads],sc[materialEnergyThreads],sm[materialEnergyThreads];
    const std::size_t blocks=gridDim.x,stride=blocks*materialEnergyThreads;double s=0,c=0,m=0;
    for(std::size_t q=std::size_t(blockIdx.x)*materialEnergyThreads+threadIdx.x;q<n;q+=stride){energyMerge(s,c,energy[q],0.);m=fmax(m,amplitude[q]);}
    energyTree(s,c,m,ss,sc,sm);
    if(threadIdx.x==0){partials[blockIdx.x]=ss[0];partials[blocks+blockIdx.x]=sc[0];partials[2*blocks+blockIdx.x]=sm[0];}
}
__global__ void __launch_bounds__(materialEnergyThreads) materialEnergyTotal(std::size_t blocks,const double* partials,double* result){
    __shared__ double ss[materialEnergyThreads],sc[materialEnergyThreads],sm[materialEnergyThreads];double s=0,c=0,m=0;
    for(std::size_t i=threadIdx.x;i<blocks;i+=materialEnergyThreads){energyMerge(s,c,partials[i],partials[blocks+i]);m=fmax(m,partials[2*blocks+i]);}
    energyTree(s,c,m,ss,sc,sm);
    if(threadIdx.x==0){result[0]=ss[0]+sc[0];result[1]=sm[0];}
}
// partials holds 3*materialEnergyReductionBlocks(n) doubles; result {energy, maximum}.
inline void launchMaterialEnergyReduction(std::size_t n,const double* energy,const double* amplitude,double* partials,double* result,cudaStream_t stream){
    const auto blocks=materialEnergyReductionBlocks(n);
    materialEnergyPartials<<<unsigned(blocks),unsigned(materialEnergyThreads),0,stream>>>(n,energy,amplitude,partials);radia_hmatrix_cuda::check(cudaGetLastError());
    materialEnergyTotal<<<1,unsigned(materialEnergyThreads),0,stream>>>(blocks,partials,result);radia_hmatrix_cuda::check(cudaGetLastError());
}
__global__ void frozenSparseDiagonal(std::size_t n,const std::size_t* offsets,
    const std::size_t* indices,const double* values,const double* reference,double* diagonal){
    const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i>=n)return;
    double tangent=0.;
    for(auto k=offsets[i];k<offsets[i+1];++k)
        if(indices[k]==i){tangent=values[k];break;}
    diagonal[i]=isfinite(tangent)&&tangent>0.?fmax(reference[i],tangent):nan("");
}

__global__ void frozenMappedDiagonal(std::size_t nd,std::size_t nq,const std::size_t* offsets,
    const std::size_t* indices,const double* values,const double* state,const double* amplitude,
    const double* law,const double* weights,const double* reference,double* diagonal){
    const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i>=nd)return;
    // The transpose row lists this basis function at the quadrature points.
    // Its sorted indices group entries by component, then by point.
    std::size_t first[4]={offsets[i],0,0,offsets[i+1]};
    for(int c=1;c<3;++c){
        auto lo=first[c-1],hi=first[3];
        while(lo<hi){const auto mid=lo+(hi-lo)/2;if(indices[mid]<c*nq)lo=mid+1;else hi=mid;}
        first[c]=lo;
    }
    std::size_t next[3]={first[0],first[1],first[2]};
    radia_hmatrix_cuda::CompensatedDeviceSum tangent;
    for(;;){
        auto q=nq;
        for(int c=0;c<3;++c)
            if(next[c]<first[c+1]&&indices[next[c]]-c*nq<q)q=indices[next[c]]-c*nq;
        if(q==nq)break;
        double norm=0.,parallel=0.;
        for(int c=0;c<3;++c){
            radia_hmatrix_cuda::CompensatedDeviceSum entry;
            while(next[c]<first[c+1]&&indices[next[c]]==c*nq+q)
                entry.add(values[next[c]++]);
            const double e=entry.get();
            norm+=e*e;
            if(amplitude[q]>0.)parallel+=e*(state[c*nq+q]/amplitude[q]);
        }
        const double secant=law[q],differential=law[nq+q];
        tangent.addProduct(weights[q],secant*norm+(differential-secant)*parallel*parallel);
    }
    const double value=tangent.get();
    diagonal[i]=isfinite(value)&&value>=0.?fmax(reference[i],value):nan("");
}

class MappedMaterial {
    using DeviceMap=radia_hmatrix_cuda::DeviceMap;
    template<class T>using Buffer=radia_hmatrix_cuda::Buffer<T>;
    std::size_t nq,nd,nk,payloadBound=0,setupBytes=0,stateBytes=0,calls=0;
    std::size_t stateEpoch=0,assembledEpoch=0,tangentCalls=0;bool frozen=false;
    int device=0;double cap,barrier,last,initial;
    // Explicit E/E^T: the host-evaluation route only.
    DeviceMap E,ET,M;FlatEvaluationOperator flat;bool matrixFree=false;
    void applyE(const double* x,double* y,cudaStream_t stream){if(matrixFree)flat.apply(x,y,stream);else E.apply(x,y,stream);}
    void applyET(const double* x,double* y,cudaStream_t stream){if(matrixFree)flat.applyTranspose(x,y,stream);else ET.apply(x,y,stream);}
    Buffer<double> m,delta,v,dv,amplitude,samples,weights,knots,c,base,field,action,pointEnergy,energyPartials,gradient,tangent,totals,massDiagonal,frozenValues;
    Buffer<int> invalid;
    std::string routeName;radia_hmatrix_cuda::HostVector<LedgerRow> ledger;
    // Reference mass exists only on the device-table route; persistent/transient bytes are exact allocation sizes.
    bool hasMass=false;double massBound=0.;std::size_t massBytes=0,massNonzeros=0,persistentBytes=0,transientBytes=0;FlatEvaluationBudget budget;
    void allocateState(const Law& law){
        m.allocate(nd);delta.allocate(nd);v.allocate(3*nq);dv.allocate(3*nq);amplitude.allocate(nq);samples.allocate(3*nq);
        knots.upload(law.knots);c.upload(law.coefficients);base.upload(law.integralBase);field.allocate(3*nq);action.allocate(3*nq);
        pointEnergy.allocate(nq);energyPartials.allocate(3*materialEnergyReductionBlocks(nq));gradient.allocate(nd);tangent.allocate(nd);totals.allocate(2);invalid.allocate(1);
        ledger.push_back({"inverse_bh_law","H2D",(law.knots.size()+law.coefficients.size()+law.integralBase.size())*sizeof(double)});
    }
public:
    MappedMaterial(const MaterialInput& in,const Law& law):nq(in.points),nd(in.dofs),nk(law.knots.size()),cap(law.cap),barrier(law.barrierSlope),last(law.lastField),initial(law.initialReluctivity){
    using namespace radia_hmatrix_cuda;
    if(!nq||nq>65536||!nd||nd>16384||in.weights.size()!=nq||in.offsets.size()!=3*nq+1||in.indices.size()!=in.values.size()||in.values.size()>4000000)
        throw std::invalid_argument("Mapped material shape or payload budget exceeded");
    for(double w:in.weights)if(!std::isfinite(w)||w<=0)throw std::invalid_argument("Material measures must be positive finite");
    validateInverseBH(law,radia_hmatrix_cuda::HostVector<double>{0.});
    SparseMap e;e.rows=3*nq;e.columns=nd;e.offsets.assign(in.offsets.begin(),in.offsets.end());e.indices.assign(in.indices.begin(),in.indices.end());e.values.assign(in.values.begin(),in.values.end());e.validate();
    const auto transpose=e.transpose();
    std::size_t bytes=0;auto add=[&](std::size_t count,std::size_t width){const auto size=checkedProduct(count,width);if(size>(std::size_t(512)<<20)-bytes)throw std::invalid_argument("Mapped material device payload exceeds 512 MiB");bytes+=size;};
    add(e.offsets.size()+e.indices.size()+transpose.offsets.size()+transpose.indices.size(),sizeof(std::size_t));
    add(e.values.size()+transpose.values.size()+law.knots.size()+law.coefficients.size()+law.integralBase.size()+18*nq+4*nd+2+3*materialEnergyReductionBlocks(nq),sizeof(double));add(1,sizeof(int));

        payloadBound=bytes;check(cudaGetDevice(&device));E.upload(e);ET.upload(transpose);
        setupBytes=(e.offsets.size()+e.indices.size()+transpose.offsets.size()+transpose.indices.size())*sizeof(std::size_t)+
            (e.values.size()+transpose.values.size()+in.weights.size()+law.knots.size()+law.coefficients.size()+law.integralBase.size())*sizeof(double);
        routeName="host-evaluation";
        ledger.push_back({"evaluation_csr_host_built","H2D",(e.offsets.size()+e.indices.size()+transpose.offsets.size()+transpose.indices.size())*sizeof(std::size_t)+
            (e.values.size()+transpose.values.size())*sizeof(double)});
        weights.upload(in.weights);ledger.push_back({"material_weights_host","H2D",in.weights.size()*sizeof(double)});allocateState(law);
    }
    // Matrix-free E/E^T from NGSolve reference tables resident on the device, with the
    // point measures and reference mass built there.
    MappedMaterial(const FlatEvaluationGroups& in,const Law& law):nq(in.at(0).points),nd(in[0].dofs),nk(law.knots.size()),cap(law.cap),barrier(law.barrierSlope),last(law.lastField),initial(law.initialReluctivity){
        using namespace radia_hmatrix_cuda;
        validateFlatEvaluation(in);validateInverseBH(law,radia_hmatrix_cuda::HostVector<double>{0.});
        // Dimension budget plus CUB scratch against live free memory; no fixed payload cap.
        payloadBound=requireFlatEvaluationDevice(in,law.knots.size()+law.coefficients.size()+law.integralBase.size(),budget);
        check(cudaGetDevice(&device));
        FlatEvaluationBuilder builder;
        builder.build(in,flat,weights,M,massDiagonal);
        matrixFree=true;routeName="device-"+flatEvaluationFamily(in)+"-matrix-free";
        hasMass=true;massBound=builder.massBound;transientBytes=builder.transientBytes;
        massNonzeros=builder.massNonzeros;massBytes=(nd+1+massNonzeros)*sizeof(std::size_t)+(massNonzeros+nd)*sizeof(double);
        for(const auto& t:builder.transfers){ledger.push_back({t.payload,t.direction,t.bytes});if(std::string(t.direction)=="H2D")setupBytes+=t.bytes;}
        allocateState(law);setupBytes+=ledger.back().bytes;frozenValues.allocate(massNonzeros);
        persistentBytes+=(M.offsets.size+M.indices.size)*sizeof(std::size_t)+M.values.size*sizeof(double);
        persistentBytes+=flat.bytes();
        for(auto* buffer:{&m,&delta,&v,&dv,&amplitude,&samples,&weights,&knots,&c,&base,&field,&action,&pointEnergy,&energyPartials,&gradient,&tangent,&totals,&massDiagonal,&frozenValues})
            persistentBytes+=buffer->size*sizeof(double);
        persistentBytes+=invalid.size*sizeof(int);
    }
    radia_hmatrix_cuda::MassOperand massOperand(){
        if(!hasMass)throw std::invalid_argument("Material context has no device-built reference mass");
        return {&M,massDiagonal.data,massBound,nd,massBytes,true};
    }
    MaterialFootprint footprint()const{return {persistentBytes,transientBytes};}
    bool deviceMass()const{return hasMass;}
    MassAction massAction(const radia_hmatrix_cuda::HostVector<double>& x){
        using namespace radia_hmatrix_cuda;
        if(!hasMass)throw std::invalid_argument("Material context has no device-built reference mass");
        if(x.size()!=nd)throw std::invalid_argument("Reference mass action dimension mismatch");
        for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite reference mass input");
        int current;check(cudaGetDevice(&current));if(current!=device)throw std::runtime_error("Mapped material belongs to another GPU");
        check(cudaMemcpy(delta.data,x.data(),nd*sizeof(double),cudaMemcpyHostToDevice));M.apply(delta.data,tangent.data,nullptr);
        MassAction out;out.y.resize(nd);check(cudaMemcpy(out.y.data(),tangent.data,nd*sizeof(double),cudaMemcpyDeviceToHost));
        out.nonzeros=massNonzeros;out.bound=massBound;return out;
    }
    // Diagnostic y=E x (transpose=false, x of size nd) or g=E^T y (transpose=true, y of size 3*nq).
    radia_hmatrix_cuda::HostVector<double> evaluationAction(const radia_hmatrix_cuda::HostVector<double>& x,bool transpose){
        using namespace radia_hmatrix_cuda;
        const auto in=transpose?3*nq:nd,out=transpose?nd:3*nq;
        if(x.size()!=in)throw std::invalid_argument("Evaluation action dimension mismatch");
        for(double value:x)if(!std::isfinite(value))throw std::invalid_argument("Nonfinite evaluation action input");
        int current;check(cudaGetDevice(&current));if(current!=device)throw std::runtime_error("Mapped material belongs to another GPU");
        double* input=transpose?field.data:delta.data;double* output=transpose?gradient.data:v.data;
        check(cudaMemcpy(input,x.data(),in*sizeof(double),cudaMemcpyHostToDevice));
        if(transpose)applyET(input,output,nullptr);else applyE(input,output,nullptr);
        frozen=false;HostVector<double> y(out);check(cudaMemcpy(y.data(),output,out*sizeof(double),cudaMemcpyDeviceToHost));return y;
    }
    const std::string& route()const{return routeName;}
    const radia_hmatrix_cuda::HostVector<LedgerRow>& transfers()const{return ledger;}
    std::size_t dofs()const{return nd;}
    MaterialStats stats()const{return {nq,nd,payloadBound,setupBytes,stateBytes,calls,1,stateEpoch,tangentCalls,false,frozen};}
    MaterialEvaluation evaluateDevice(const double* state,const double* direction,cudaStream_t stream){
        using namespace radia_hmatrix_cuda;
        if(calls==std::numeric_limits<std::size_t>::max())throw std::overflow_error("Material evaluation counter exhausted");
        frozen=false;if(stateEpoch==std::numeric_limits<std::size_t>::max())throw std::overflow_error("Material state epoch exhausted");++stateEpoch;
        int current;check(cudaGetDevice(&current));if(current!=device)throw std::runtime_error("Mapped material belongs to another GPU");
        if(!state)throw std::invalid_argument("Missing device material state");
        const bool hasDirection=direction!=nullptr;
        check(cudaMemsetAsync(invalid.data,0,sizeof(int),stream));
        applyE(state,v.data,stream);
        if(hasDirection)applyE(direction,dv.data,stream);
        const unsigned blocks=unsigned((nq+127)/128);materialAmplitudes<<<blocks,128,0,stream>>>(nq,v.data,amplitude.data);check(cudaGetLastError());
        inverseLawKernel<<<blocks,128,0,stream>>>(amplitude.data,nq,knots.data,nk,c.data,base.data,cap,barrier,last,initial,samples.data);check(cudaGetLastError());
        materialPointFields<<<blocks,128,0,stream>>>(nq,v.data,hasDirection?dv.data:nullptr,amplitude.data,samples.data,weights.data,field.data,action.data,pointEnergy.data,invalid.data);check(cudaGetLastError());
        int failed=0;check(cudaMemcpyAsync(&failed,invalid.data,sizeof(int),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));if(failed)throw std::runtime_error("Invalid mapped inverse BH tangent or energy");
        applyET(field.data,gradient.data,stream);if(hasDirection)applyET(action.data,tangent.data,stream);
        launchMaterialEnergyReduction(nq,pointEnergy.data,amplitude.data,energyPartials.data,totals.data,stream);
        MaterialEvaluation out;
        double scalar[2];
        check(cudaMemcpyAsync(scalar,totals.data,2*sizeof(double),cudaMemcpyDeviceToHost,stream));
        check(cudaStreamSynchronize(stream));
        out.energy=scalar[0];out.maximumMagnetization=scalar[1];out.ownedDeviceBytes=payloadBound;
        if(!std::isfinite(out.energy)||!std::isfinite(out.maximumMagnetization))throw std::runtime_error("Nonfinite mapped material energy");++calls;return out;
    }
    const double* gradientDevice()const{return gradient.data;}
    std::size_t frozenTangentScalarBytes()const{return matrixFree?sizeof(int):0;}
    template<class StateAllocator,class DirectionAllocator=std::allocator<double>>
    MaterialEvaluation evaluate(const std::vector<double,StateAllocator>& state,const std::vector<double,DirectionAllocator>& direction){
        using namespace radia_hmatrix_cuda;
        if(state.size()!=nd||(!direction.empty()&&direction.size()!=nd))throw std::invalid_argument("Material state or direction dimension mismatch");
        for(double x:state)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite material state");
        for(double x:direction)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite material direction");
        int current;check(cudaGetDevice(&current));
        if(current!=device)throw std::runtime_error("Mapped material belongs to another GPU");
        const auto uploaded=(state.size()+direction.size())*sizeof(double);
        if(uploaded>std::numeric_limits<std::size_t>::max()-stateBytes)throw std::overflow_error("Material upload counter exhausted");
        check(cudaMemcpy(m.data,state.data(),nd*sizeof(double),cudaMemcpyHostToDevice));
        if(!direction.empty())check(cudaMemcpy(delta.data,direction.data(),nd*sizeof(double),cudaMemcpyHostToDevice));
        stateBytes+=uploaded;
        auto out=evaluateDevice(m.data,direction.empty()?nullptr:delta.data,nullptr);
        out.gradient.resize(nd);
        check(cudaMemcpy(out.gradient.data(),gradient.data,nd*sizeof(double),cudaMemcpyDeviceToHost));
        if(!direction.empty()){
            out.tangentAction.resize(nd);
            check(cudaMemcpy(out.tangentAction.data(),tangent.data,nd*sizeof(double),cudaMemcpyDeviceToHost));
        }
        for(double x:out.gradient)if(!std::isfinite(x))throw std::runtime_error("Nonfinite mapped material gradient");
        for(double x:out.tangentAction)if(!std::isfinite(x))throw std::runtime_error("Nonfinite mapped material tangent action");
        return out;
    }
    double measure(){
        using namespace radia_hmatrix_cuda;
        int current;
        check(cudaGetDevice(&current));
        if(current!=device)throw std::runtime_error("Mapped material belongs to another GPU");
        check(cudaMemset(amplitude.data,0,nq*sizeof(double)));
        launchMaterialEnergyReduction(nq,weights.data,amplitude.data,energyPartials.data,totals.data,nullptr);
        double result;
        check(cudaMemcpy(&result,totals.data,sizeof(double),cudaMemcpyDeviceToHost));
        if(!std::isfinite(result)||result<=0.)throw std::runtime_error("Invalid device material measure");
        return result;
    }
    MaterialEvaluation coneAction(const BoundaryVector<double>& state,
        const BoundaryVector<double>& direction, const BoundaryVector<double>& slack,double coneCap,double strength,bool assemble=false,bool addToVolume=false)
    {
        using namespace radia_hmatrix_cuda;
        if (!matrixFree || state.size() != nd || (!direction.empty() && direction.size() != nd)
            || slack.size() != nq || !std::isfinite(coneCap) || coneCap <= 0. || !std::isfinite(strength) || strength < 0.)
            throw std::invalid_argument("Invalid device cone action payload");
        for (double x : state) if (!std::isfinite(x)) throw std::invalid_argument("Nonfinite cone state");
        for (double x : direction) if (!std::isfinite(x)) throw std::invalid_argument("Nonfinite cone direction");
        for (double x : slack)
            if (!std::isfinite(x) || x <= 0.) throw std::invalid_argument("Cone slack must be finite and positive");
        int current;
        check(cudaGetDevice(&current));
        if (current != device) throw std::runtime_error("Mapped material belongs to another GPU");
        const auto uploaded = checkedProduct(checkedSum({state.size(),direction.size(),slack.size()}), sizeof(double));
        if (uploaded > std::numeric_limits<std::size_t>::max() - stateBytes)
            throw std::overflow_error("Material upload counter exhausted");
        frozen = false;
        check(cudaMemcpy(m.data,state.data(),nd*sizeof(double),cudaMemcpyHostToDevice));
        check(cudaMemcpy(samples.data,slack.data(),nq*sizeof(double),cudaMemcpyHostToDevice));
        applyE(m.data,v.data,nullptr);
        const bool tangentRequested = !direction.empty();
        if (tangentRequested) {
            check(cudaMemcpy(delta.data,direction.data(),nd*sizeof(double),cudaMemcpyHostToDevice));
            applyE(delta.data,dv.data,nullptr);
        }
        stateBytes += uploaded;
        check(cudaMemset(invalid.data,0,sizeof(int)));
        check(cudaMemset(amplitude.data,0,nq*sizeof(double)));
        conePointFields<<<unsigned((nq+127)/128),128>>>(
            nq,v.data,tangentRequested?dv.data:nullptr,samples.data,weights.data,coneCap,strength,
            field.data,action.data,pointEnergy.data,invalid.data);
        check(cudaGetLastError());
        int failed;
        check(cudaMemcpy(&failed,invalid.data,sizeof(int),cudaMemcpyDeviceToHost));
        if (failed) throw std::runtime_error("Nonfinite device cone response");
        applyET(field.data,gradient.data,nullptr);
        MaterialEvaluation result;
        result.gradient.resize(nd);
        check(cudaMemcpy(result.gradient.data(),gradient.data,nd*sizeof(double),cudaMemcpyDeviceToHost));
        if (tangentRequested) {
            applyET(action.data,tangent.data,nullptr);
            result.tangentAction.resize(nd);
            check(cudaMemcpy(result.tangentAction.data(),tangent.data,nd*sizeof(double),cudaMemcpyDeviceToHost));
        }
        launchMaterialEnergyReduction(nq,pointEnergy.data,amplitude.data,energyPartials.data,totals.data,nullptr);
        check(cudaMemcpy(&result.energy,totals.data,sizeof(double),cudaMemcpyDeviceToHost));
        result.energy *= strength;
        if (!std::isfinite(result.energy)) throw std::runtime_error("Nonfinite device cone energy");
        for (double x : result.gradient)
            if (!std::isfinite(x)) throw std::runtime_error("Nonfinite device cone gradient");
        for (double x : result.tangentAction)
            if (!std::isfinite(x)) throw std::runtime_error("Nonfinite device cone tangent action");
        if (assemble) {
            assembledEpoch=0;
            if(!addToVolume)check(cudaMemset(frozenValues.data,0,frozenValues.size*sizeof(double)));
            check(cudaMemset(invalid.data,0,sizeof(int)));
            flat.addFrozenTangent(M,v.data,nullptr,nullptr,weights.data,frozenValues.data,
                                  invalid.data,nullptr,samples.data,coneCap,strength);
            check(cudaMemcpy(&failed,invalid.data,sizeof(int),cudaMemcpyDeviceToHost));
            if (failed) throw std::runtime_error("Cone tangent leaves the device mass pattern");
            if (stateEpoch == std::numeric_limits<std::size_t>::max())
                throw std::overflow_error("Material state epoch exhausted");
            result.linearizationEpoch=++stateEpoch;
            assembledEpoch=stateEpoch;
        }
        result.ownedDeviceBytes = payloadBound;
        return result;
    }
    // Device-built on the reference mass pattern: an inner iteration then costs one sparse product, not E and E^T.
    std::size_t freezeDevice(cudaStream_t stream){
        using namespace radia_hmatrix_cuda;
        if(matrixFree){
            assembledEpoch=0;
            check(cudaMemsetAsync(frozenValues.data,0,frozenValues.size*sizeof(double),stream));check(cudaMemsetAsync(invalid.data,0,sizeof(int),stream));
            flat.addFrozenTangent(M,v.data,amplitude.data,samples.data,weights.data,frozenValues.data,invalid.data,stream);
            int failed=0;check(cudaMemcpyAsync(&failed,invalid.data,sizeof(int),cudaMemcpyDeviceToHost,stream));check(cudaStreamSynchronize(stream));
            if(failed)throw std::runtime_error("Frozen material tangent leaves the reference mass pattern");
        }
        if(matrixFree)assembledEpoch=stateEpoch;
        frozen=true;return stateEpoch;
    }
    template<class Allocator>MaterialEvaluation linearize(const std::vector<double,Allocator>& state){
        auto out=evaluate(state,{});
        out.linearizationEpoch=freezeDevice(nullptr);
        return out;
    }
    void frozenDiagonal(const double* reference,double* result,cudaStream_t stream,std::size_t expectedEpoch){
        if(!frozen||!expectedEpoch||expectedEpoch!=stateEpoch)
            throw std::invalid_argument("Stale material linearization epoch");
        const auto blocks=unsigned((nd+255)/256);
        if(matrixFree)
            frozenSparseDiagonal<<<blocks,256,0,stream>>>(nd,M.offsets.data,M.indices.data,
                frozenValues.data,reference,result);
        else
            frozenMappedDiagonal<<<blocks,256,0,stream>>>(nd,nq,ET.offsets.data,ET.indices.data,
                ET.values.data,v.data,amplitude.data,samples.data,weights.data,reference,result);
        radia_hmatrix_cuda::check(cudaGetLastError());
    }
    std::size_t assembledTangentEpoch() const { return assembledEpoch; }
    // Factor the caller's patches with the assembled tangent of this epoch.
    void factorPatches(radia_hmatrix_cuda::PatchPreconditioner& patches,cudaStream_t stream,std::size_t epoch)
    {
        if(!matrixFree||!epoch||epoch!=assembledEpoch)
            throw std::invalid_argument("Stale assembled Newton tangent");
        patches.factor(M,frozenValues.data,1.,stream);
    }
    // The shared Newton driver can evaluate trials between tangent solves.
    // Its explicitly selected Jacobian lives in frozenValues, independent of
    // the disposable point fields. Ordinary linearization epochs still expire.
    void applyAssembledTangent(const double* direction,double* output,cudaStream_t stream,std::size_t epoch){
        using namespace radia_hmatrix_cuda;
        if(!matrixFree||!epoch||epoch!=assembledEpoch)
            throw std::invalid_argument("Stale assembled Newton tangent");
        if(tangentCalls==std::numeric_limits<std::size_t>::max())
            throw std::overflow_error("Material action counter exhausted");
        sparseMapApply<<<unsigned((nd+255)/256),256,0,stream>>>(
            nd,M.offsets.data,M.indices.data,frozenValues.data,direction,output);
        check(cudaGetLastError());
        ++tangentCalls;
    }
    void applyFrozenDevice(const double* direction,double* output,cudaStream_t stream,std::size_t expectedEpoch){
        using namespace radia_hmatrix_cuda;
        if(!frozen||!expectedEpoch||expectedEpoch!=stateEpoch)throw std::invalid_argument("Stale material linearization epoch");
        int current;check(cudaGetDevice(&current));if(current!=device)throw std::runtime_error("Mapped material belongs to another GPU");
        if(tangentCalls==std::numeric_limits<std::size_t>::max())throw std::overflow_error("Material action counter exhausted");
        if(matrixFree){radia_hmatrix_cuda::sparseMapApply<<<unsigned((nd+255)/256),256,0,stream>>>(nd,M.offsets.data,M.indices.data,frozenValues.data,direction,output);check(cudaGetLastError());}
        else{applyE(direction,dv.data,stream);
            materialPointFields<<<unsigned((nq+127)/128),128,0,stream>>>(nq,v.data,dv.data,amplitude.data,samples.data,weights.data,field.data,action.data,pointEnergy.data,invalid.data);check(cudaGetLastError());
            applyET(action.data,output,stream);}
        ++tangentCalls;
    }
    radia_hmatrix_cuda::HostVector<double> tangentAction(const radia_hmatrix_cuda::HostVector<double>& direction,std::size_t expectedEpoch){
        using namespace radia_hmatrix_cuda;
        if(direction.size()!=nd)throw std::invalid_argument("Material direction dimension mismatch");
        for(double x:direction)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite material direction");
        if(!frozen||!expectedEpoch||expectedEpoch!=stateEpoch)throw std::invalid_argument("Stale material linearization epoch");
        check(cudaMemcpy(delta.data,direction.data(),nd*sizeof(double),cudaMemcpyHostToDevice));check(cudaStreamSynchronize(nullptr));
        const auto uploaded=nd*sizeof(double);if(uploaded>std::numeric_limits<std::size_t>::max()-stateBytes)throw std::overflow_error("Material upload counter exhausted");stateBytes+=uploaded;
        applyFrozenDevice(delta.data,tangent.data,nullptr,expectedEpoch);HostVector<double> out(nd,HostFaultAllocator<double>("bh.tangent-download"));check(cudaMemcpy(out.data(),tangent.data,nd*sizeof(double),cudaMemcpyDeviceToHost));
        for(double x:out)if(!std::isfinite(x))throw std::runtime_error("Nonfinite frozen material tangent action");return out;
    }
};
inline MaterialEvaluation evaluateMappedMaterial(const MaterialInput& input,const Law& law,const radia_hmatrix_cuda::HostVector<double>& state,const radia_hmatrix_cuda::HostVector<double>& direction){
    MappedMaterial context(input,law);return context.evaluate(state,direction);
}
}
