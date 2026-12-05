/* SPDX-License-Identifier: MPL-2.0 */
// Included inside the gateway namespace, after validated CSR/AMS definitions.
struct OwnedArray {
    mxArray* value=nullptr;
    explicit OwnedArray(const mxArray* source){value=mxDuplicateArray(source);
        if(!value)throw std::bad_alloc();mexMakeArrayPersistent(value);}
    ~OwnedArray(){if(value)mxDestroyArray(value);}
    OwnedArray(const OwnedArray&)=delete;
};
using Handle=uint64_t;
Handle nextHandle(Handle tag){
    static Handle generation=Handle(std::chrono::high_resolution_clock::now().time_since_epoch().count())&0x0000ffffffffffffULL;
    if(generation==0x0000ffffffffffffULL)throw std::runtime_error("resident generation exhausted");
    return (tag<<48)|++generation;
}
Handle handleValue(const mxArray* a,Handle tag){
    if(mxGetClassID(a)!=mxUINT64_CLASS||mxIsComplex(a)||mxGetNumberOfElements(a)!=1)
        throw std::runtime_error("typed uint64 resident handle required");
    Handle h=*static_cast<const Handle*>(mxGetData(a));
    if((h>>48)!=tag)throw std::runtime_error("resident handle type mismatch");return h;
}
mxArray* handleArray(Handle h){auto a=mxCreateNumericMatrix(1,1,mxUINT64_CLASS,mxREAL);*static_cast<Handle*>(mxGetData(a))=h;return a;}
void clearResidentContexts();
void registerResidentExit(){static bool registered=false;if(!registered){mexAtExit(clearResidentContexts);registered=true;}}
mxArray* gpuCopy(const double* p,int n){Output out(n);ck(cudaMemcpy(out.data(),p,size_t(n)*sizeof(double),cudaMemcpyDeviceToDevice));return mxGPUCreateMxArrayOnGPU(out.a);}
