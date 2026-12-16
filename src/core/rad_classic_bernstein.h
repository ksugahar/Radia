#pragma once

#include <cmath>

#ifdef __CUDACC__
#define RAD_CLASSIC_BERNSTEIN_HD __host__ __device__
#else
#define RAD_CLASSIC_BERNSTEIN_HD
#endif

namespace rad_classic_field {

RAD_CLASSIC_BERNSTEIN_HD inline double BernsteinLogTarget(double constant, double tolerance)
{
    return .5*std::log(constant/tolerance);
}

RAD_CLASSIC_BERNSTEIN_HD inline int BernsteinOrder(double t, double log_target, int maximum)
{
    const double rho = t + std::sqrt(1. + t*t);
    const double log_rho = std::log(rho);
    if(!(log_rho >= log_target/maximum)) return 0;
    const int order = int(std::ceil(log_target/log_rho));
    return order <= maximum ? order : 0;
}

inline double BernsteinClearanceRatio(int order, double log_target)
{
    return std::sinh(log_target/order);
}

} // namespace rad_classic_field

#undef RAD_CLASSIC_BERNSTEIN_HD
