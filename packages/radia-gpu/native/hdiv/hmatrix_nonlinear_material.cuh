// Shared host Newton/globalization control; all domain operator/tangent work is CUDA.
#pragma once
#include "hmatrix_bh_material.cuh"
#include "newton_armijo.hpp"
#include "hmatrix_material_solver.cuh"
#include "hdiv_resident_python_api.hpp"
#include <tuple>
namespace radia_hmatrix_cuda {
__global__ void newtonResidualVector(std::size_t n,const double* gradient,const double* demag,
    const double* rhs,double* negativeResidual){
    const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i<n)negativeResidual[i]=-(gradient[i]+demag[i]-rhs[i]);
}
__global__ void newtonTrialState(std::size_t n,const double* state,const double* step,double alpha,double* trial){
    const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i<n)trial[i]=state[i]+alpha*step[i];
}
__global__ void newtonSubtractLoad(std::size_t n,double* demag,const double* rhs){
    const auto i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i<n)demag[i]-=rhs[i];
}
enum class NewtonTrialDecision { reject, armijo, residual };

inline NewtonTrialDecision assessNewtonTrial(radia_hdiv_bh::MappedMaterial& material,
    const double* referenceEnergy,cudaStream_t stream,double trialEnergy,double trialResidual,
    double tolerance,double alpha,double decrement,double slope,double curvature,std::size_t& scalarResultBytes){
    if(!std::isfinite(trialEnergy))return NewtonTrialDecision::reject;
    if(std::isfinite(trialResidual)&&trialResidual<=tolerance)return NewtonTrialDecision::residual;
    const double materialChange=material.pointEnergyChange(referenceEnergy,stream);
    scalarResultBytes+=sizeof(double);
    if(newtonArmijoAccepts(materialChange+alpha*(slope+.5*alpha*curvature),alpha,decrement))
        return NewtonTrialDecision::armijo;
    return NewtonTrialDecision::reject;
}

template<class RhsAllocator,class StateAllocator>inline radia_hdiv_python::NewtonResult solveNonlinearMaterialOperand(Resident& op,radia_hdiv_bh::MappedMaterial& material,
    const MassOperand& preparedReferenceMass,const std::vector<double,RhsAllocator>& rhs,const std::vector<double,StateAllocator>& initial,const radia_hdiv_python::NewtonOptions& options){
    const auto n=op.dimension();
    if(!op.isDemag()||material.dofs()!=n||rhs.size()!=n||initial.size()!=n||!preparedReferenceMass.map||!preparedReferenceMass.diagonal||preparedReferenceMass.n!=n||
       !std::isfinite(options.tolerance)||options.tolerance<=0||options.tolerance>1e-6||!std::isfinite(options.linearTolerance)||options.linearTolerance<=0||options.linearTolerance>1e-4||
       options.maximumIterations<1||options.maximumIterations>100||options.maximumLinearIterations<1||options.maximumLinearIterations>100000||options.preconditioner<0||options.preconditioner>3||options.degree<1||options.degree>64||!std::isfinite(options.lowerFraction)||options.lowerFraction<=0||options.lowerFraction>=1)
        throw std::invalid_argument("Invalid shared Newton options or dimensions");
    const bool patch=options.preconditioner==3;
    if(patch&&!op.patches)throw std::invalid_argument("This operator was prepared without preconditioner patches");
    if(options.preconditioner!=0&&!patch&&!preparedReferenceMass.hasBound)throw std::invalid_argument("Reference mass lacks its spectral bound");
    for(double v:rhs)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite Newton RHS");
    for(double v:initial)if(!std::isfinite(v))throw std::invalid_argument("Nonfinite Newton initial state");
    const bool chebyshev=options.preconditioner==1||options.preconditioner==2,graph=options.preconditioner==2;
    const std::size_t bytes=checkedProduct(n,sizeof(double)),workBytes=checkedProduct(bytes,chebyshev?6:7);
    std::size_t free,total;
    check(cudaMemGetInfo(&free,&total));
    const auto reserve=std::max(std::size_t(2)<<30,total/5);
    const auto pointBytes=checkedProduct(material.pointCount(),sizeof(double));
    if(free<=reserve||workBytes>free-reserve||pointBytes>free-reserve-workBytes)throw std::runtime_error("Newton GPU memory reserve exceeded");
    const auto stream=op.executionStream();
    const unsigned grid=unsigned((n+255)/256);
    BlasHandle blas(stream);
    Buffer<double> b,x,nm,r,delta,trial,diagonal,referenceEnergy;
    for(auto* vector:{&b,&x,&nm,&r,&delta,&trial})vector->allocate(n);
    auto referenceMass=preparedReferenceMass;
    if(!chebyshev){
        diagonal.allocate(n);
        referenceMass.diagonal=diagonal.data;
    }
    check(cudaMemcpyAsync(b.data,rhs.data(),bytes,cudaMemcpyHostToDevice,stream));
    check(cudaMemcpyAsync(x.data,initial.data(),bytes,cudaMemcpyHostToDevice,stream));
    radia_hdiv_python::NewtonResult result;
    result.inputBytes=checkedProduct(bytes,2);
    auto norm=[&](const double* v){
        double value;
        blasCheck(cublasDnrm2(blas.value,int(n),v,1,&value));
        result.scalarResultBytes+=sizeof(double);
        return value;
    };
    auto dot=[&](const double* a,const double* b){
        double value;
        blasCheck(cublasDdot(blas.value,int(n),a,1,b,1,&value));
        result.scalarResultBytes+=sizeof(double);
        return value;
    };
    const double sourceNorm=std::max(norm(b.data),std::numeric_limits<double>::min());
    double* acceptedState=x.data;
    double* trialState=trial.data;
    auto evaluate=[&](const double* state,bool freeze){
        auto mat=material.evaluateDevice(state,nullptr,stream);
        result.scalarResultBytes+=sizeof(int)+2*sizeof(double);
        if(freeze){
            mat.linearizationEpoch=material.freezeDevice(stream);
            result.scalarResultBytes+=material.frozenTangentScalarBytes();
        }
        op.applyDevice(state,nm.data);
        newtonResidualVector<<<grid,256,0,stream>>>(n,material.gradientDevice(),nm.data,b.data,r.data);
        check(cudaGetLastError());
        const double residual=norm(r.data)/sourceNorm;
        const double energy=mat.energy+.5*dot(state,nm.data)-dot(b.data,state);
        return std::make_tuple(residual,energy,mat.linearizationEpoch);
    };
    for(int iteration=0;iteration<=options.maximumIterations;++iteration){
        const auto current=evaluate(acceptedState,true);
        const double residual=std::get<0>(current),energy=std::get<1>(current);
        const auto epoch=std::get<2>(current);
        result.residual=residual;
        result.energy=energy;
        if(!std::isfinite(residual)||!std::isfinite(energy))throw std::runtime_error("Nonfinite Newton original residual or energy");
        // Re-evaluate the original equation at every accepted state.
        if(residual<=options.tolerance){
            result.x.resize(n);
            check(cudaMemcpyAsync(result.x.data(),acceptedState,bytes,cudaMemcpyDeviceToHost,stream));
            check(cudaStreamSynchronize(stream));
            result.outputBytes=bytes;
            return result;
        }
        if(iteration==options.maximumIterations)throw std::runtime_error("Shared Newton failed original residual convergence");
        const auto action=[&](const double* direction,double* output,cudaStream_t actionStream){
            material.applyFrozenDevice(direction,output,actionStream,epoch);
        };
        if(patch)material.factorPatches(*op.patches,stream,epoch);
        if(!chebyshev)material.frozenDiagonal(preparedReferenceMass.diagonal,diagonal.data,stream,epoch);
        const auto linear=solveMaterialOperand(op,referenceMass,HostVector<double>{},1.,options.linearTolerance,
            options.maximumLinearIterations,nullptr,false,graph,chebyshev,options.degree,options.lowerFraction,action,r.data,delta.data,true,patch?op.patches.get():nullptr);
        result.graphLaunches+=linear.preconditionerGraphLaunches;
        result.scalarResultBytes+=linear.scalarResultBytes;
        const double decrement=dot(r.data,delta.data);
        if(!std::isfinite(decrement)||decrement<=0)throw std::runtime_error("Newton direction is not descending");
        if(!referenceEnergy.data)referenceEnergy.allocate(material.pointCount());
        material.savePointEnergy(referenceEnergy.data,stream);
        newtonSubtractLoad<<<grid,256,0,stream>>>(n,nm.data,b.data);
        check(cudaGetLastError());
        const double slope=dot(delta.data,nm.data);
        op.applyDevice(delta.data,nm.data);
        const double curvature=dot(delta.data,nm.data);
        double alpha=1;
        int backtracks=0;
        bool accepted=false,certified=false;
        while(alpha>1e-10){
            newtonTrialState<<<grid,256,0,stream>>>(n,acceptedState,delta.data,alpha,trialState);
            check(cudaGetLastError());
            const auto [trialResidual,trialEnergy,trialEpoch]=evaluate(trialState,false);
            const auto decision=assessNewtonTrial(material,referenceEnergy.data,stream,trialEnergy,trialResidual,
                options.tolerance,alpha,decrement,slope,curvature,result.scalarResultBytes);
            if(decision!=NewtonTrialDecision::reject){
                accepted=true;certified=decision==NewtonTrialDecision::residual;break;
            }
            alpha*=.5;
            ++backtracks;
        }
        if(!accepted)throw std::runtime_error("Shared Newton Armijo line search failed; last accepted state unchanged");
        result.history.push_back({residual,energy,alpha,linear.relativeResidual,linear.iterations,backtracks,certified});
        std::swap(acceptedState,trialState);
    }
    throw std::runtime_error("Shared Newton unreachable convergence state");
}
// Checked host reference mass (MATLAB gateway), uploaded once per Newton solve.
template<class RhsAllocator,class StateAllocator>inline radia_hdiv_python::NewtonResult solveNonlinearMaterial(Resident& op,radia_hdiv_bh::MappedMaterial& material,
    const SparseMap& referenceMass,const std::vector<double,RhsAllocator>& rhs,const std::vector<double,StateAllocator>& initial,const radia_hdiv_python::NewtonOptions& options){
    if(referenceMass.rows!=op.dimension()||referenceMass.columns!=op.dimension())throw std::invalid_argument("Invalid shared Newton options or dimensions");
    HostMass prepared(referenceMass,true);return solveNonlinearMaterialOperand(op,material,prepared.operand(),rhs,initial,options);
}
// Device-built reference mass owned by the flat material context; no host mass crosses.
template<class RhsAllocator,class StateAllocator>inline radia_hdiv_python::NewtonResult solveNonlinearMaterial(Resident& op,radia_hdiv_bh::MappedMaterial& material,
    const std::vector<double,RhsAllocator>& rhs,const std::vector<double,StateAllocator>& initial,const radia_hdiv_python::NewtonOptions& options){
    return solveNonlinearMaterialOperand(op,material,material.massOperand(),rhs,initial,options);
}
}
