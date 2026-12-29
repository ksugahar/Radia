#pragma once
#include <cmath>

namespace radia_hmatrix_cuda {
inline bool newtonArmijoAccepts(double change,double alpha,double decrement){
    return std::isfinite(change)&&change<0.&&change<=-1e-4*alpha*decrement;
}
}
