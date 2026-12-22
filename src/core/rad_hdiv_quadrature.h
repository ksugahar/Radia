#pragma once

#include <cmath>
#include <cfloat>

#ifdef __CUDACC__
#define RAD_HDIV_QUADRATURE_HD __host__ __device__
#else
#define RAD_HDIV_QUADRATURE_HD
#endif

namespace rad_hdiv {

constexpr int HexNearOuterCount = 7;

RAD_HDIV_QUADRATURE_HD inline bool UseHexNearOuter(int originalCount, bool direct,
                                                    bool touching, bool near)
{
    return originalCount == 9 && direct && !touching && near;
}

RAD_HDIV_QUADRATURE_HD inline void HexNearOuterNode(int index, double& point, double& weight)
{
    const double points[HexNearOuterCount] = {
        0.025446043828620737, 0.12923440720030277, 0.2970774243113014, 0.5,
        0.7029225756886985, 0.8707655927996972, 0.9745539561713793};
    const double weights[HexNearOuterCount] = {
        0.06474248308443485, 0.13985269574463833, 0.19091502525255947, 0.2089795918367347,
        0.19091502525255947, 0.13985269574463833, 0.06474248308443485};
    point = points[index];
    weight = weights[index];
}

RAD_HDIV_QUADRATURE_HD inline bool CurvedCornerTouch(const int* a, int na, const int* b, int nb)
{
    int shared = 0;
    for (int i = 0; i < na; ++i)
        for (int j = 0; j < nb; ++j)
            if (a[i] == b[j]) { ++shared; break; }
    return shared >= 2 || (shared == 1 && (na == 3 || nb == 3));
}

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

template<class Map>
RAD_HDIV_QUADRATURE_HD inline bool HexInverse(
    const double* nodes, const double target[3], double reference[3], Map map)
{
    reference[0] = reference[1] = reference[2] = 0.5;
    double last_finite[3] = {0.5, 0.5, 0.5};
    bool valid_jacobian_seen = false;
    double scale = 0.0;
    for (int node = 1; node < 27; ++node) {
        const double dx = nodes[3*node] - nodes[0];
        const double dy = nodes[3*node + 1] - nodes[1];
        const double dz = nodes[3*node + 2] - nodes[2];
        scale = ReferenceMax(scale, std::sqrt(dx*dx + dy*dy + dz*dz));
    }
    const double tolerance = 2e-11*ReferenceMax(scale, 1.0) + 1e-13;
    for (int iteration = 0; iteration < 20; ++iteration) {
        double mapped[3], jacobian[3][3];
        map(nodes, reference, mapped, jacobian);
        const double residual[3] = {
            mapped[0]-target[0], mapped[1]-target[1], mapped[2]-target[2]};
        const double norm = std::sqrt(
            residual[0]*residual[0] + residual[1]*residual[1]
            + residual[2]*residual[2]);
        if (norm <= tolerance)
            return true;
        const double determinant =
            jacobian[0][0]*(jacobian[1][1]*jacobian[2][2]-jacobian[1][2]*jacobian[2][1])
          - jacobian[0][1]*(jacobian[1][0]*jacobian[2][2]-jacobian[1][2]*jacobian[2][0])
          + jacobian[0][2]*(jacobian[1][0]*jacobian[2][1]-jacobian[1][1]*jacobian[2][0]);
        if (!ReferenceFinite(determinant) || std::fabs(determinant) < 1e-18) {
            if (!valid_jacobian_seen) return false;
            break;
        }
        valid_jacobian_seen = true;
        const double inverse[3][3] = {
            {(jacobian[1][1]*jacobian[2][2]-jacobian[1][2]*jacobian[2][1])/determinant,
             (jacobian[0][2]*jacobian[2][1]-jacobian[0][1]*jacobian[2][2])/determinant,
             (jacobian[0][1]*jacobian[1][2]-jacobian[0][2]*jacobian[1][1])/determinant},
            {(jacobian[1][2]*jacobian[2][0]-jacobian[1][0]*jacobian[2][2])/determinant,
             (jacobian[0][0]*jacobian[2][2]-jacobian[0][2]*jacobian[2][0])/determinant,
             (jacobian[0][2]*jacobian[1][0]-jacobian[0][0]*jacobian[1][2])/determinant},
            {(jacobian[1][0]*jacobian[2][1]-jacobian[1][1]*jacobian[2][0])/determinant,
             (jacobian[0][1]*jacobian[2][0]-jacobian[0][0]*jacobian[2][1])/determinant,
             (jacobian[0][0]*jacobian[1][1]-jacobian[0][1]*jacobian[1][0])/determinant}};
        for (int row = 0; row < 3; ++row)
            reference[row] -= inverse[row][0]*residual[0]
                            + inverse[row][1]*residual[1]
                            + inverse[row][2]*residual[2];
        if (!ReferenceFinite(reference[0]) || !ReferenceFinite(reference[1])
                || !ReferenceFinite(reference[2])) {
            for (int k = 0; k < 3; ++k) reference[k] = last_finite[k];
            break;
        }
        for (int k = 0; k < 3; ++k) last_finite[k] = reference[k];
    }
    // A non-self near pair has no singular point inside this source host.
    // Exact inversion improves the radial anchor but is not required: every
    // finite in-cube anchor gives the same exact six-cone partition.  Keep the
    // final finite Newton point rather than rejecting a valid curved element
    // merely because the exterior target has no reference-space inverse.
    for (int axis = 0; axis < 3; ++axis)
        reference[axis] = ClampReference(reference[axis]);
    return valid_jacobian_seen;
}

template<class HexMap, class QuadMapPoint, class QuadMapTangent>
RAD_HDIV_QUADRATURE_HD inline bool HexClosestReference(
    const double* nd27, const double X[3], double xi[3], HexMap hexMap, QuadMapPoint quadMapPoint, QuadMapTangent quadMapTangent)
{
    double inverse[3];
    const bool converged = HexInverse(nd27, X, inverse, hexMap);
    // HexQ2Inverse returns at convergence before its clamp, so a converged exterior target comes back
    // with an out-of-cube reference point; a converged interior target is the closest point itself.
    const double slack = 1e-9;
    if (converged
            && inverse[0] >= -slack && inverse[0] <= 1.0+slack
            && inverse[1] >= -slack && inverse[1] <= 1.0+slack
            && inverse[2] >= -slack && inverse[2] <= 1.0+slack) {
        for (int k = 0; k < 3; ++k) xi[k] = ClampReference(inverse[k]);
        return true;
    }
    // Exterior (or unresolved) target: the closest point lies on the boundary.  Solve the closest-point
    // problem on each of the six Q2 faces and keep the nearest; a clamped reference inverse is only the
    // closest point in the reference metric, which a skewed cell tilts away from the physical one.
    double best = 0.0;
    bool found = false;
    for (int fixed_axis = 0; fixed_axis < 3; ++fixed_axis) {
        const int axis_a = (fixed_axis + 1) % 3;
        const int axis_b = (fixed_axis + 2) % 3;
        for (int side = 0; side < 2; ++side) {
            double nd9[27];
            for (int iv = 0; iv < 3; ++iv)
                for (int iu = 0; iu < 3; ++iu) {
                    int idx[3];
                    idx[fixed_axis] = 2*side;
                    idx[axis_a] = iu;
                    idx[axis_b] = iv;
                    const double* src = &nd27[3*(idx[0] + 3*idx[1] + 9*idx[2])];
                    double* dst = &nd9[3*(iu + 3*iv)];
                    dst[0] = src[0]; dst[1] = src[1]; dst[2] = src[2];
                }
            double uv[2] = {0.5, 0.5};
            if (!QuadClosestReference(nd9, X, uv, quadMapPoint, quadMapTangent)) continue;
            double mapped[3];
            quadMapPoint(nd9, uv, mapped);
            const double dx = mapped[0]-X[0], dy = mapped[1]-X[1], dz = mapped[2]-X[2];
            const double d2 = dx*dx + dy*dy + dz*dz;
            if (ReferenceFinite(d2) && (!found || d2 < best)) {
                best = d2;
                found = true;
                xi[fixed_axis] = (double)side;
                xi[axis_a] = uv[0];
                xi[axis_b] = uv[1];
            }
        }
    }
    return found;
}

} // namespace rad_hdiv

#undef RAD_HDIV_QUADRATURE_HD
