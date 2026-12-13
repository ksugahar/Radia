#include "mex_error_boundary.hpp"
/* SPDX-License-Identifier: MPL-2.0 */
// Experimental FP64 AMS execution of an existing NGSolve/Radia hierarchy.
// Host: validation/control only. Device: all vector, matrix and coarse solve work.
#include "mex.h"
#include "gpu/mxGPUArray.h"
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include <cmath>
#include <algorithm>
#include <atomic>
#include <climits>
#include <memory>
#include <string>
#include <stdexcept>
#include <vector>
#include <unordered_map>
#include <chrono>
#include <cstdint>
#include "ams_fem_host.hpp"
#include "../../../packages/radia-gpu/native/snapshot.hpp"
#include "../../../packages/radia-gpu/native/fem/fem_ams.cuh"
#include "../../../packages/radia-gpu/native/fem/fem_krylov.cuh"
namespace {
#include "../../../packages/radia-gpu/native/ams_core.cuh"
const mxArray* field(const mxArray* a,const char* name) {
    if(!mxIsStruct(a)||mxGetNumberOfElements(a)!=1) throw std::runtime_error("scalar struct required");
    auto v=mxGetField(a,0,name); if(!v) throw std::runtime_error(std::string("missing field: ")+name); return v;
}
double scalar(const mxArray* a) {
    if(!mxIsDouble(a)||mxIsComplex(a)||mxGetNumberOfElements(a)!=1||!std::isfinite(mxGetScalar(a)))
        throw std::runtime_error("finite real double metadata scalar required");
    return mxGetScalar(a);
}
int integer(const mxArray* a) { double x=scalar(a); if(x<0||x>INT_MAX||x!=floor(x)) throw std::runtime_error("invalid int32 dimension"); return int(x); }
std::string word(const mxArray* a) {
    if(!mxIsChar(a)) throw std::runtime_error("character metadata required");
    char* p=mxArrayToString(a); if(!p) throw std::runtime_error("invalid text");
    std::string s(p); mxFree(p); return s;
}
struct Input {
    Flag validation;
    Input()=default;explicit Input(int* shared):validation(shared){}
    std::vector<const mxGPUArray*> refs;
    ~Input(){ for(auto p:refs) mxGPUDestroyGPUArray(p); }
    template<class V> const V* get(const mxArray* a,mxClassID type,size_t count) {
        if(!mxIsGPUArray(a)) throw std::runtime_error("numerical arrays must be gpuArray; CPU fallback is disabled");
        auto p=mxGPUCreateFromMxArray(a); refs.push_back(p);
        if(mxGPUGetClassID(p)!=type||mxGPUGetComplexity(p)!=mxREAL||mxGPUGetNumberOfElements(p)!=count)
            throw std::runtime_error("GPU array type/length mismatch");
        return static_cast<const V*>(mxGPUGetDataReadOnly(p));
    }
};
Node device_node(const mxArray* a,Input& in){
    Node v;
    if(mxIsGPUArray(a)){
        auto p=mxGPUCreateFromMxArray(a);in.refs.push_back(p);
        if(mxGPUGetComplexity(p)!=mxREAL)throw std::runtime_error("real GPU snapshot array required");
        auto type=mxGPUGetClassID(p);
        if(type==mxINT32_CLASS)v.kind=Node::integers;
        else if(type==mxDOUBLE_CLASS)v.kind=Node::reals;
        else throw std::runtime_error("typed int32/FP64 GPU snapshot required");
        v.device=mxGPUGetDataReadOnly(p);v.count=mxGPUGetNumberOfElements(p);
    }else if(mxIsStruct(a)){
        if(mxGetNumberOfElements(a)!=1)throw std::runtime_error("scalar snapshot struct required");
        v.kind=Node::record;
        for(int i=0;i<mxGetNumberOfFields(a);++i){auto name=mxGetFieldNameByNumber(a,i);v.fields[name]=device_node(field(a,name),in);}
    }else if(mxIsCell(a)){
        v.kind=Node::list;for(size_t i=0;i<mxGetNumberOfElements(a);++i)v.children.push_back(device_node(mxGetCell(a,i),in));
    }else if(mxIsLogicalScalar(a)){v.kind=Node::logical;v.boolean=mxIsLogicalScalarTrue(a);}
    else if(mxIsChar(a)){v.kind=Node::text;v.word=word(a);}
    else{v.kind=Node::number;v.scalar=scalar(a);}
    return v;
}
void finite_vec(Input& in,const mxArray* a,int n,const double*& result,bool positive=false){
    result=in.get<double>(a,mxDOUBLE_CLASS,n);
    verify_vec<<<(n+T-1)/T,T,0,launch_stream>>>(n,result,positive,in.validation.p);
}
struct Output {mxGPUArray* a;explicit Output(int n){mwSize s=n;a=mxGPUCreateGPUArray(1,&s,mxDOUBLE_CLASS,mxREAL,MX_GPU_INITIALIZE_VALUES);}~Output(){mxGPUDestroyGPUArray(a);}double* data(){return static_cast<double*>(mxGPUGetData(a));}};
#include "ams_resident.cuh"
#include "ams_nonlinear.cuh"
#include "ams_fem.cuh"
void run(int nlhs,mxArray** out,int nrhs,const mxArray** args){
    if(nrhs>0 && mxIsChar(args[0])) {
        auto command=word(args[0]);
        mxInitGPU();
        if(femCommand(command,nlhs,out,nrhs,args)||nonlinearCommand(command,nlhs,out,nrhs,args))return;
        throw std::runtime_error("Unknown AMS command");
    }
    throw std::runtime_error("A resident HCurl command is required");
}
}
#ifdef RADIA_MEX_SHARED_GATEWAY
#define RADIA_AMS_ENTRY dispatchCudaAms
#else
#define RADIA_AMS_ENTRY mexFunction
#endif
void RADIA_AMS_ENTRY(int nl,mxArray** out,int nr,const mxArray** in){

    char errorMessage[2048]={0};
    if(!radia_mex::checked(run,nl,out,nr,in,errorMessage,sizeof(errorMessage))){
        mexErrMsgIdAndTxt("radia:cuda:ams","%s",errorMessage);
    }
}
