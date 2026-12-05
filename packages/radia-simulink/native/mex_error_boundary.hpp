#pragma once
#include "mex.h"
#include <cstdio>
#include <exception>
#include <stdexcept>

namespace radia_mex {
using Dispatcher=void(*)(int,mxArray**,int,const mxArray**);
class DispatchError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
class ProjectionError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
// This call frame must finish exception destruction before mexFunction asks
// MATLAB to raise an error. Do not inline it back into the error gateway.
#ifdef _MSC_VER
__declspec(noinline)
#else
__attribute__((noinline))
#endif
inline bool checked(Dispatcher dispatch,int nl,mxArray** out,int nr,const mxArray** in,
                    char* message,std::size_t capacity,
                    const char** identifier=nullptr) noexcept {
    try{dispatch(nl,out,nr,in);return true;}
    catch(const DispatchError& error){
        if(identifier)*identifier="radia:mex:DispatchFailed";
        std::snprintf(message,capacity,"%s",error.what());
    }
    catch(const ProjectionError& error){
        if(identifier)*identifier="radia:cuda:projection";
        std::snprintf(message,capacity,"%s",error.what());
    }
    catch(const std::exception& error){std::snprintf(message,capacity,"%s",error.what());}
    catch(...){std::snprintf(message,capacity,"Unknown native exception");}
    return false;
}
}
