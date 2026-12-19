#pragma once

#include <cmath>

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

constexpr double ConeSinhMinWidth = 1e-3;
constexpr double ConeSinhMaxWidth = 1.0;

// One-sided sinh nodes on [0,1] for a peak of width b at 0 (Johnston-Elliott): r = b sinh(2 mu t),
// mu = asinh(1/b)/2, so r(1) = 1 and 1/sqrt(b^2 + r^2) = 1/(b cosh(2 mu t)) cancels against dr/dt.
// Below ConeSinhMinWidth the plain rule already resolves the peak (error O(b^2)); above
// ConeSinhMaxWidth the peak is wider than the interval.  Always the fine rule.
RAD_HDIV_QUADRATURE_HD inline int SinhOneSided(
    const double* glr, const double* gwr, int nqr, double b, double* xn, double* xw)
{
    if (b >= ConeSinhMinWidth && b < ConeSinhMaxWidth) {
        const double mu = 0.5*std::asinh(1.0/b);
        for (int i = 0; i < nqr; ++i) {
            const double arg = 2.0*mu*glr[i];
            xn[i] = b*std::sinh(arg);
            xw[i] = gwr[i]*2.0*b*mu*std::cosh(arg);
        }
    } else {
        for (int i = 0; i < nqr; ++i) { xn[i] = glr[i]; xw[i] = gwr[i]; }
    }
    return nqr;
}
// Two-sided sinh nodes on [0,1] for a peak of width b at t0: t = t0 + b sinh(mu (2u-1) - eta) with
// mu = [asinh(t0/b) + asinh((1-t0)/b)]/2 and eta = [asinh(t0/b) - asinh((1-t0)/b)]/2, so t(0) = 0
// and t(1) = 1.  Unlike the ray and fan radii, the edge integrand carries no vanishing Jacobian, so
// its peak keeps a mass of order b ln(1/b) however small b is and the substitution is applied for
// every positive width (it turns the model peak into a constant); only a peak wider than the
// interval takes the coarse plain rule.
RAD_HDIV_QUADRATURE_HD inline int SinhTwoSided(
    const double* glr, const double* gwr, int nqr,
    const double* gla, const double* gwa, int nqa,
    double t0, double b, double* xn, double* xw)
{
    if (b > 0.0 && b < ConeSinhMaxWidth) {
        const double s0 = std::asinh(t0/b), s1 = std::asinh((1.0-t0)/b);
        const double mu = 0.5*(s0 + s1), eta = 0.5*(s0 - s1);
        for (int i = 0; i < nqr; ++i) {
            const double arg = mu*(2.0*glr[i]-1.0) - eta;
            xn[i] = t0 + b*std::sinh(arg);
            xw[i] = gwr[i]*2.0*b*mu*std::cosh(arg);
        }
        return nqr;
    }
    for (int i = 0; i < nqa; ++i) { xn[i] = gla[i]; xw[i] = gwa[i]; }
    return nqa;
}

} // namespace rad_hdiv

#undef RAD_HDIV_QUADRATURE_HD
