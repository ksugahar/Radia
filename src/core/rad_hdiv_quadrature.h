#pragma once

#include <cmath>
#include <cfloat>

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

RAD_HDIV_QUADRATURE_HD inline double ClampReference(double value)
{
    return value < 0.0 ? 0.0 : (1.0 < value ? 1.0 : value);
}

RAD_HDIV_QUADRATURE_HD inline double ReferenceMax(double a, double b)
{
    return a < b ? b : a;
}

RAD_HDIV_QUADRATURE_HD inline bool ReferenceFinite(double value)
{
    return value >= -DBL_MAX && value <= DBL_MAX;
}

template<class MapPoint, class MapTangent>
RAD_HDIV_QUADRATURE_HD inline bool QuadClosestReference(
    const double* nodes, const double target[3], double reference[2], MapPoint mapPoint, MapTangent mapTangent)
{
    auto squared_distance = [&](const double uv[2]) {
        double mapped[3];
        mapPoint(nodes, uv, mapped);
        const double dx = mapped[0]-target[0];
        const double dy = mapped[1]-target[1];
        const double dz = mapped[2]-target[2];
        return dx*dx + dy*dy + dz*dz;
    };
    double best_distance = 0.0;
    bool found = false;
    for (int iv = 0; iv <= 4; ++iv) {
        for (int iu = 0; iu <= 4; ++iu) {
            const double candidate[2] = {0.25*iu, 0.25*iv};
            const double distance = squared_distance(candidate);
            if (ReferenceFinite(distance) && (!found || distance < best_distance)) {
                found = true;
                best_distance = distance;
                reference[0] = candidate[0];
                reference[1] = candidate[1];
            }
        }
    }
    if (!found) return false;

    for (int iteration = 0; iteration < 40; ++iteration) {
        double mapped[3], tangent[3][2];
        mapTangent(nodes, reference, mapped, tangent);
        const double residual[3] = {
            mapped[0]-target[0], mapped[1]-target[1], mapped[2]-target[2]};
        const double current_distance = residual[0]*residual[0]
                                      + residual[1]*residual[1]
                                      + residual[2]*residual[2];
        const double normal00 = tangent[0][0]*tangent[0][0]
                              + tangent[1][0]*tangent[1][0]
                              + tangent[2][0]*tangent[2][0];
        const double normal01 = tangent[0][0]*tangent[0][1]
                              + tangent[1][0]*tangent[1][1]
                              + tangent[2][0]*tangent[2][1];
        const double normal11 = tangent[0][1]*tangent[0][1]
                              + tangent[1][1]*tangent[1][1]
                              + tangent[2][1]*tangent[2][1];
        const double rhs0 = tangent[0][0]*residual[0]
                          + tangent[1][0]*residual[1]
                          + tangent[2][0]*residual[2];
        const double rhs1 = tangent[0][1]*residual[0]
                          + tangent[1][1]*residual[1]
                          + tangent[2][1]*residual[2];
        const double determinant = normal00*normal11-normal01*normal01;
        if (!ReferenceFinite(determinant) || determinant <= 1e-30) return false;
        double delta0 = (normal11*rhs0-normal01*rhs1)/determinant;
        double delta1 = (normal00*rhs1-normal01*rhs0)/determinant;
        // At an active bound, solve the tangential normal equation. Clipping
        // a coupled step can leave a spurious tangential displacement when
        // the residual points out of the square.
        const bool fixed0 = (reference[0] == 0.0 && rhs0 >= 0.0)
                         || (reference[0] == 1.0 && rhs0 <= 0.0);
        const bool fixed1 = (reference[1] == 0.0 && rhs1 >= 0.0)
                         || (reference[1] == 1.0 && rhs1 <= 0.0);
        if (fixed0 && fixed1) return true;
        if (fixed0) {
            delta0 = 0.0;
            delta1 = rhs1/normal11;
        } else if (fixed1) {
            delta0 = rhs0/normal00;
            delta1 = 0.0;
        }
        bool accepted = false;
        double alpha = 1.0;
        for (int line_search = 0; line_search < 16; ++line_search, alpha *= 0.5) {
            const double trial[2] = {
                ClampReference(reference[0]-alpha*delta0),
                ClampReference(reference[1]-alpha*delta1)};
            const double step0 = trial[0]-reference[0];
            const double step1 = trial[1]-reference[1];
            if (std::sqrt(step0*step0+step1*step1) <= 2e-12) return true;
            const double trial_distance = squared_distance(trial);
            if (ReferenceFinite(trial_distance) && trial_distance <=
                    current_distance + 1e-15*ReferenceMax(current_distance, 1e-30)) {
                reference[0] = trial[0];
                reference[1] = trial[1];
                accepted = true;
                if (current_distance-trial_distance <=
                        1e-13*ReferenceMax(current_distance, 1e-30))
                    return true;
                break;
            }
        }
        if (!accepted) {
            // Gauss-Newton need not be a descent direction on a strongly
            // curved Q2 face.  Fall back to the projected gradient, scaled by
            // the local metric, and keep the same monotone line search.
            const double metric_scale = ReferenceMax(normal00+normal11, 1e-30);
            alpha = 1.0;
            for (int line_search = 0; line_search < 24;
                    ++line_search, alpha *= 0.5) {
                const double trial[2] = {
                    ClampReference(reference[0]-alpha*rhs0/metric_scale),
                    ClampReference(reference[1]-alpha*rhs1/metric_scale)};
                const double step0 = trial[0]-reference[0];
                const double step1 = trial[1]-reference[1];
                if (std::sqrt(step0*step0+step1*step1) <= 2e-12) return true;
                const double trial_distance = squared_distance(trial);
                if (ReferenceFinite(trial_distance) && trial_distance <=
                        current_distance + 1e-15*ReferenceMax(current_distance, 1e-30)) {
                    reference[0] = trial[0];
                    reference[1] = trial[1];
                    accepted = true;
                    if (current_distance-trial_distance <=
                            1e-13*ReferenceMax(current_distance, 1e-30))
                        return true;
                    break;
                }
            }
        }
        if (!accepted) {
            // For a non-self pair there is no singular point on this host.
            // Any in-square anchor gives an exact four-fan partition; the
            // finite coarse-grid minimizer retained above is therefore a
            // valid deterministic endpoint when local closest-point descent
            // stalls.  A degenerate metric still fails above.
            return true;
        }
    }
    // The retained finite anchor still parameterizes the complete quad.  The
    // richer inner Gauss rule controls integration accuracy independently of
    // closest-point convergence.
    return true;
}

} // namespace rad_hdiv

#undef RAD_HDIV_QUADRATURE_HD
