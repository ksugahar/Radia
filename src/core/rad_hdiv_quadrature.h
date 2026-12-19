#pragma once

#ifdef __CUDACC__
#define RAD_HDIV_QUADRATURE_HD __host__ __device__
#else
#define RAD_HDIV_QUADRATURE_HD
#endif

namespace rad_hdiv {

// Push one node and its weight through the C2 smootherstep on [0, 1].
RAD_HDIV_QUADRATURE_HD inline void GradeQuadratureNode(
    double s, double weight, double& node, double& gradedWeight)
{
    node = s*s*s*(10.0 - 15.0*s + 6.0*s*s);
    gradedWeight = weight*30.0*s*s*(1.0-s)*(1.0-s);
}

} // namespace rad_hdiv

#undef RAD_HDIV_QUADRATURE_HD
