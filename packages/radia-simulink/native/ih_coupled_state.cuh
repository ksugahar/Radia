// Persistent coupled IH state. Operator storage must outlive this context.
#pragma once
#include "ih_complex_solver.cuh"
#include "ih_thermal_kernels.cuh"
#include <memory>
#include <climits>
#include <vector>
namespace radia_ih_cuda {
struct CoupledOperators {
    ComplexCSRView eddy,lossProjection,thermalSystem;
    ComplexPreconditioner eddyPreconditioner{};
    RealCSRView stiffness,convection,heatProjection;
    const cuDoubleComplex* rhsPerAmp;
    const double *lossWeights,*constantCoefficients,*initialTemperature;
    std::size_t heatSamples;
    unsigned lossComponents;
    double dt,conductivity,convectionScale;
    // Dynamic ESIM/material owners must supply their real update function.
    // It runs before each solve with the accepted temperature on device.
    bool dynamicMaterial;
    void (*updateMaterial)(void*,cudaStream_t,const double*,double);
    void* materialOwner;
    ComplexSolver::Result (*solveMaterial)(void*,ComplexSolver&,double,int)=nullptr;
    void (*commitMaterial)(void*)=nullptr;
    void (*resetMaterial)(void*)=nullptr;
    void* thermalOwner=nullptr;
    ComplexSolver::Result (*solveThermal)(void*,ComplexSolver&,const double*,const double*,double,double,double*)=nullptr;
    void (*commitThermal)(void*)=nullptr;
    void (*resetThermal)(void*)=nullptr;
    const cuDoubleComplex* voltageProjection=nullptr;
    double coilResistance=0.,energyRelativeLimit=1e-6,energyPowerFloor=1e-12;
};
class CoupledState {
    CoupledOperators op_;
    std::unique_ptr<ComplexSolver> eddy_,thermal_;
    double *heat_=nullptr,*candidateHeat_=nullptr,*load_=nullptr,*temperature_=nullptr,*candidate_=nullptr,*controls_=nullptr;
    cuDoubleComplex* acceptedElectromagnetic_=nullptr;
    int* invalid_=nullptr;
    double* powerReport_=nullptr;
    double acceptedPower_[5]{},candidatePower_[5]{};
    cudaEvent_t heatReady_=nullptr;
    std::size_t steps_=0;
    ComplexSolver::Result lastEddy_{},lastThermal_{};
    void release()noexcept {
        // Solver destructors synchronize their own streams before state release.
        thermal_.reset();eddy_.reset();
        if(heatReady_)cudaEventDestroy(heatReady_);
        for(auto* p:{heat_,candidateHeat_,load_,temperature_,candidate_,controls_})if(p)cudaFree(p);
        if(acceptedElectromagnetic_)cudaFree(acceptedElectromagnetic_);
        if(invalid_)cudaFree(invalid_);
        if(powerReport_)cudaFree(powerReport_);
    }
public:
    CoupledState(const CoupledState&)=delete;
    CoupledState& operator=(const CoupledState&)=delete;
    explicit CoupledState(CoupledOperators op):op_(op) {
        if(!op.eddy.rows||op.eddy.rows>INT_MAX||!op.thermalSystem.rows||op.thermalSystem.rows>INT_MAX||
           !op.heatSamples||op.heatSamples>INT_MAX||!op.lossComponents||
           op.lossComponents>INT_MAX/op.heatSamples||
           (op.convection.values&&op.convection.rows!=op.thermalSystem.rows)||op.lossProjection.rows!=op.heatSamples*op.lossComponents||
           op.heatProjection.rows!=op.thermalSystem.rows||op.stiffness.rows!=op.thermalSystem.rows||
           !std::isfinite(op.dt)||op.dt<=0.||!std::isfinite(op.conductivity)||op.conductivity<0.||
           !std::isfinite(op.convectionScale)||op.convectionScale<0.||
           !op.rhsPerAmp||!op.lossWeights||!op.constantCoefficients||!op.initialTemperature)
            throw std::invalid_argument("Invalid coupled IH operator dimensions or parameters");
        if(op.dynamicMaterial&&!op.updateMaterial)throw std::invalid_argument("Dynamic ESIM/material update is missing; frozen substitution is forbidden");
        std::size_t available,total;cudaCheck(cudaMemGetInfo(&available,&total));
        const auto reserve=std::max<std::size_t>(2ULL<<30,total/5);
        // Includes solver workspaces, state and controls, not caller-owned operators.
        const auto need=(op.eddy.rows*(op.eddyPreconditioner.precision==PreconditionerPrecision::None?10:12)+op.thermalSystem.rows*9+2)*sizeof(cuDoubleComplex)+
            (2*op.heatSamples+3*op.thermalSystem.rows+7)*sizeof(double)+2*sizeof(BiCGState)+sizeof(int);
        if(available<=reserve||need>available-reserve)throw std::runtime_error("IH resident state exceeds GPU memory budget");
        try {
            eddy_=std::make_unique<ComplexSolver>(op.eddy,op.eddyPreconditioner);
            thermal_=std::make_unique<ComplexSolver>(op.thermalSystem,ComplexPreconditioner{},true);
            cudaCheck(cudaMalloc(&acceptedElectromagnetic_,op.eddy.rows*sizeof(cuDoubleComplex)));
            cudaCheck(cudaMalloc(&heat_,op.heatSamples*sizeof(double)));
            cudaCheck(cudaMalloc(&candidateHeat_,op.heatSamples*sizeof(double)));
            cudaCheck(cudaMalloc(&load_,op.thermalSystem.rows*sizeof(double)));
            cudaCheck(cudaMalloc(&temperature_,op.thermalSystem.rows*sizeof(double)));
            cudaCheck(cudaMalloc(&candidate_,op.thermalSystem.rows*sizeof(double)));
            cudaCheck(cudaMalloc(&controls_,2*sizeof(double)));cudaCheck(cudaMalloc(&invalid_,sizeof(int)));
            cudaCheck(cudaMalloc(&powerReport_,5*sizeof(double)));
            cudaCheck(cudaEventCreateWithFlags(&heatReady_,cudaEventDisableTiming));reset();
        }catch(...){release();throw;}
    }
    void abandonAfterDeviceReset() noexcept {
        if(eddy_)eddy_->abandonAfterDeviceReset();
        if(thermal_)thermal_->abandonAfterDeviceReset();
        heat_=candidateHeat_=load_=temperature_=candidate_=controls_=nullptr;
        acceptedElectromagnetic_=nullptr;invalid_=nullptr;heatReady_=nullptr;powerReport_=nullptr;
    }
    std::size_t ownedBytes()const {
        return eddy_->ownedBytes()+thermal_->ownedBytes()+op_.eddy.rows*sizeof(cuDoubleComplex)+
            (2*op_.heatSamples+3*op_.thermalSystem.rows+7)*sizeof(double)+sizeof(int);
    }
    ~CoupledState(){release();}
    void reset() {
        std::fill(acceptedPower_,acceptedPower_+5,0.);
        cudaCheck(cudaMemcpyAsync(temperature_,op_.initialTemperature,op_.thermalSystem.rows*sizeof(double),cudaMemcpyDeviceToDevice,thermal_->stream()));
        cudaCheck(cudaMemsetAsync(heat_,0,op_.heatSamples*sizeof(double),thermal_->stream()));
        cudaCheck(cudaMemsetAsync(acceptedElectromagnetic_,0,op_.eddy.rows*sizeof(cuDoubleComplex),thermal_->stream()));
        cudaCheck(cudaStreamSynchronize(thermal_->stream()));if(op_.resetMaterial)op_.resetMaterial(op_.materialOwner);if(op_.resetThermal)op_.resetThermal(op_.thermalOwner);steps_=0;lastEddy_={};lastThermal_={};
    }
    // Called only at the Simulink discrete Update boundary. Outputs observes
    // accepted state; no thermal vector is returned merely to re-upload it.
    void update(double current,double ambient,double tolerance=1e-10,int maxIterations=2000) {
        if(!std::isfinite(current)||!std::isfinite(ambient))throw std::invalid_argument("Nonfinite IH controls");
        const double controls[2]={current,ambient};
        cudaCheck(cudaMemcpyAsync(controls_,controls,sizeof(controls),cudaMemcpyHostToDevice,eddy_->stream()));
        if(op_.updateMaterial)op_.updateMaterial(op_.materialOwner,eddy_->stream(),temperature_,current);
        scaleDrive<<<unsigned((op_.eddy.rows+127)/128),128,0,eddy_->stream()>>>(op_.rhsPerAmp,controls_,op_.eddy.rows,eddy_->rhs());
        const auto eddyResult=op_.solveMaterial?op_.solveMaterial(op_.materialOwner,*eddy_,tolerance,maxIterations):eddy_->solve(tolerance,maxIterations);
        quadraticLoss<<<unsigned((op_.heatSamples+127)/128),128,0,eddy_->stream()>>>(op_.lossProjection,eddy_->solution(),op_.lossWeights,op_.heatSamples,op_.lossComponents,candidateHeat_);
        cudaCheck(cudaEventRecord(heatReady_,eddy_->stream()));
        cudaCheck(cudaStreamWaitEvent(thermal_->stream(),heatReady_,0));
        const auto blocks=unsigned((op_.thermalSystem.rows+127)/128);
        thermalLoad<<<blocks,128,0,thermal_->stream()>>>(op_.heatProjection,candidateHeat_,load_);
        ComplexSolver::Result thermalResult{};
        cudaCheck(cudaMemsetAsync(invalid_,0,sizeof(int),thermal_->stream()));
        if(op_.voltageProjection){
            certifyIHPower<<<1,1,0,thermal_->stream()>>>(op_.voltageProjection,eddy_->solution(),load_,op_.constantCoefficients,
                op_.eddy.rows,op_.thermalSystem.rows,current,op_.coilResistance,op_.energyRelativeLimit,op_.energyPowerFloor,powerReport_,invalid_);
            int bad=0;cudaCheck(cudaMemcpyAsync(&bad,invalid_,sizeof(int),cudaMemcpyDeviceToHost,thermal_->stream()));
            cudaCheck(cudaMemcpyAsync(candidatePower_,powerReport_,sizeof(candidatePower_),cudaMemcpyDeviceToHost,thermal_->stream()));
            cudaCheck(cudaStreamSynchronize(thermal_->stream()));if(bad)throw std::runtime_error("Independent IH port/heat power balance rejected; accepted state preserved");
        }
        if(op_.solveThermal){
            thermalResult=op_.solveThermal(op_.thermalOwner,*thermal_,temperature_,load_,ambient,op_.dt,candidate_);
        }else{
            thermalIncrementRHS<<<blocks,128,0,thermal_->stream()>>>(op_.stiffness,op_.convection,load_,temperature_,op_.constantCoefficients,controls_+1,op_.dt,op_.conductivity,op_.convectionScale,thermal_->rhs());
            thermalResult=thermal_->solve(tolerance,maxIterations);
            thermalCandidate<<<blocks,128,0,thermal_->stream()>>>(temperature_,thermal_->solution(),candidate_,invalid_,op_.thermalSystem.rows);
        }
        int invalid=0;cudaCheck(cudaMemcpyAsync(&invalid,invalid_,sizeof(int),cudaMemcpyDeviceToHost,thermal_->stream()));
        cudaCheck(cudaStreamSynchronize(thermal_->stream()));
        if(invalid)throw std::runtime_error("IH candidate temperature rejected; accepted state preserved");
        cudaCheck(cudaMemcpyAsync(acceptedElectromagnetic_,eddy_->solution(),op_.eddy.rows*sizeof(cuDoubleComplex),cudaMemcpyDeviceToDevice,thermal_->stream()));
        cudaCheck(cudaStreamSynchronize(thermal_->stream()));
        if(op_.commitMaterial)op_.commitMaterial(op_.materialOwner);
        if(op_.commitThermal)op_.commitThermal(op_.thermalOwner);
        if(op_.voltageProjection)std::copy(candidatePower_,candidatePower_+5,acceptedPower_);
        std::swap(temperature_,candidate_);std::swap(heat_,candidateHeat_);lastEddy_=eddyResult;lastThermal_=thermalResult;++steps_;
    }
    const double* powerBalance()const{return acceptedPower_;}
    // Explicit observation only; never an intermediate Simulink transfer.
    std::vector<cuDoubleComplex> electromagneticState() {
        std::vector<cuDoubleComplex> out(op_.eddy.rows);
        cudaCheck(cudaMemcpyAsync(out.data(),acceptedElectromagnetic_,out.size()*sizeof(cuDoubleComplex),cudaMemcpyDeviceToHost,eddy_->stream()));
        cudaCheck(cudaStreamSynchronize(eddy_->stream()));return out;
    }
    std::size_t temperatureSize() const { return op_.thermalSystem.rows; }
    std::size_t heatSize() const { return op_.heatSamples; }

    void copyTemperature(double* output) {
        cudaCheck(cudaMemcpyAsync(output, temperature_, temperatureSize() * sizeof(double),
                                  cudaMemcpyDeviceToHost, thermal_->stream()));
        cudaCheck(cudaStreamSynchronize(thermal_->stream()));
    }
    void copyHeat(double* output) {
        cudaCheck(cudaMemcpyAsync(output, heat_, heatSize() * sizeof(double),
                                  cudaMemcpyDeviceToHost, thermal_->stream()));
        cudaCheck(cudaStreamSynchronize(thermal_->stream()));
    }
    ComplexSolver::Result eddyResult()const{return lastEddy_;}
    ComplexSolver::Result thermalResult()const{return lastThermal_;}
    std::size_t steps()const{return steps_;}
};
} // namespace radia_ih_cuda
