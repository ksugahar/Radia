#pragma once

#include <cmath>
#include "src/core/rad_constants.h"

#if defined(__CUDACC__)
#define RADIA_PEEC_HD __host__ __device__
#else
#define RADIA_PEEC_HD
#endif

namespace radia_peec_filament {

constexpr double PEEC_MU_0 = RadConst::MU_0;
constexpr double PEEC_INV_FOUR_PI = RadConst::INV_FOUR_PI;

struct Vector {
    double x, y, z;
};

enum class CrossSectionType : int { RECTANGULAR, CIRCULAR };

struct Segment {
    Vector center, direction;
    double length, width, height, sigma;
    CrossSectionType cross_section_type = CrossSectionType::RECTANGULAR;
    int parent_segment = -1;
};

RADIA_PEEC_HD inline double SelfInductance(const Segment& seg);
RADIA_PEEC_HD inline double SelfInductanceRectangular(const Segment& seg);
RADIA_PEEC_HD inline double SelfInductanceCircular(const Segment& seg);
RADIA_PEEC_HD inline double MutualInductanceRectBar(
        const Segment& seg_i, const Segment& seg_j,
        int);
RADIA_PEEC_HD inline double MutualInductance(const Segment& seg_i,
                                            const Segment& seg_j);
template<int Depth>
RADIA_PEEC_HD inline double MutualInductanceFourfil(const Segment& seg_i, const Segment& seg_j);

RADIA_PEEC_HD inline double SelfInductance(const Segment& seg) {
    // Dispatch to rectangular or circular formula based on cross-section type
    if (seg.cross_section_type == CrossSectionType::CIRCULAR) {
        return SelfInductanceCircular(seg);
    } else {
        return SelfInductanceRectangular(seg);
    }
}

RADIA_PEEC_HD inline double SelfInductanceRectangular(const Segment& seg) {
    // Full Rosa/Grover formula for rectangular cross-section
    //
    // Reference:
    //   Rosa, NBS Scientific Paper 169 (1908)
    //   Grover, "Inductance Calculations", Dover, 1946
    //   Ruehli, IBM J. Res. Dev., 16(5), 470-481, 1972
    //
    // Exact double-volume integral of 1/R for rectangular conductor.
    // L = mu_0 * l * Y(l, w, h)
    // where Y contains asinh, atan, and rational correction terms.

    double l = seg.length;
    double w = seg.width;
    double h = seg.height;

    // Minimum dimension check
    if (w < 1e-15) w = 1e-10;
    if (h < 1e-15) h = 1e-10;
    if (l < 1e-15) return 0.0;

    // Normalize by length
    double wn = w / l;
    double tn = h / l;

    // Derived quantities
    double aw = std::sqrt(wn * wn + 1.0);
    double at = std::sqrt(tn * tn + 1.0);
    double r  = std::sqrt(wn * wn + tn * tn);
    double ar = std::sqrt(wn * wn + tn * tn + 1.0);

    double z = 0.0;

    // Base terms (1/4 coefficient)
    z += 0.25 * (
        (1.0 / wn) * std::asinh(wn / at) +
        (1.0 / tn) * std::asinh(tn / aw) +
        std::asinh(1.0 / r)
    );

    // Correction terms (1/24 coefficient) - 6 additional terms
    z += (1.0 / 24.0) * (
        (tn * tn / wn) * std::asinh(wn / (tn * at * (r + ar))) +
        (wn * wn / tn) * std::asinh(tn / (wn * aw * (r + ar))) +
        (tn * tn / (wn * wn)) * std::asinh(wn * wn / (tn * r * (at + ar))) +
        (wn * wn / (tn * tn)) * std::asinh(tn * tn / (wn * r * (aw + ar))) +
        (1.0 / (wn * tn * tn)) * std::asinh(wn * tn * tn / (at * (aw + ar))) +
        (1.0 / (tn * wn * wn)) * std::asinh(tn * wn * wn / (aw * (at + ar)))
    );

    // Arctangent corrections (1/6 coefficient)
    z -= (1.0 / 6.0) * (
        (1.0 / (wn * tn)) * std::atan(wn * tn / ar) +
        (tn / wn) * std::atan(wn / (tn * ar)) +
        (wn / tn) * std::atan(tn / (wn * ar))
    );

    // Rational corrections (1/60 coefficient)
    z -= (1.0 / 60.0) * (
        ((ar + r + tn + at) * tn * tn) /
            ((ar + r) * (r + tn) * (tn + at) * (at + ar)) +
        ((ar + r + wn + aw) * wn * wn) /
            ((ar + r) * (r + wn) * (wn + aw) * (aw + ar)) +
        (ar + aw + 1.0 + at) /
            ((ar + aw) * (aw + 1.0) * (1.0 + at) * (at + ar))
    );

    // Inverse distance corrections (1/20 coefficient)
    z -= (1.0 / 20.0) * (
        1.0 / (r + ar) + 1.0 / (aw + ar) + 1.0 / (at + ar)
    );

    z *= (2.0 / RadConst::PI);
    z *= l;

    return z * PEEC_MU_0;
}

RADIA_PEEC_HD inline double SelfInductanceCircular(const Segment& seg) {
    // Exact Neumann formula for self-inductance of a circular wire segment.
    //
    // References:
    //   F. W. Grover, "Inductance Calculations", Dover, 1946
    //   H. A. Aebischer and B. Aebischer, "Improved formulae for the
    //   inductance of straight wires", Advanced Electromagnetics, 3(1),
    //   pp. 31-43, 2014
    //   L. Giussani et al., IEEE Trans. Magn. 2022 (submarine cable PEEC)
    //
    // Exact double-volume Neumann integral for a cylindrical conductor
    // of length l and radius r with uniform current distribution:
    //
    //   L = (mu_0/2pi) * [l*asinh(l/r) - sqrt(l^2+r^2) + r + l/4]
    //
    // where asinh(l/r) = ln((sqrt(l^2+r^2) + l) / r).
    // The l/4 term is the DC internal inductance (mu_0*l/(8*pi)).
    //
    // For l >> r this reduces to Grover: (mu_0/2pi)*l*[ln(2l/r) - 3/4].
    // For l/r < 10 the Grover approximation has > 4% error (Giussani
    // et al. Fig.5); this exact formula is accurate for all l/r > 0.

    double l = seg.length;

    // Extract wire radius.
    // For circular cross-section, width = height = diameter, so r = width/2.
    // Note: seg.area() returns width*height (rectangular area), NOT pi*r^2,
    // so we must not compute r = sqrt(area/pi) for circular segments.
    double r = std::fmin(seg.width, seg.height) / 2.0;

    // Minimum cross-section check
    if (r < 1e-15) r = 1e-6;
    if (l < 1e-15) return 0.0;

    double d = std::sqrt(l * l + r * r);  // sqrt(l^2 + r^2)
    double L_ext = l * std::log((d + l) / r) - d + r;  // external
    double L_int = l * 0.25;                             // internal (DC)

    return (PEEC_MU_0 / (2.0 * RadConst::PI)) * (L_ext + L_int);
}

RADIA_PEEC_HD inline double MutualInductanceRectBar(
        const Segment& seg_i, const Segment& seg_j,
        int) {
    // Volume-averaged mutual inductance between two parallel rectangular
    // bars.  Decomposes each cross-section into n_gauss x n_gauss Gauss
    // quadrature points and averages the filamentary Neumann mutual
    // inductance over all pairs.
    //
    //   M_bar = (1/A_i*A_j) * integral_Ai integral_Aj M_fil(p_i, p_j) dA_i dA_j
    //
    // This correctly accounts for the finite cross-section geometry that
    // the filamentary formula ignores.
    //
    // Reference: Ruehli 1972 Section 6, eq. (19): "partial mutual
    //   inductance is computed from a finite number of filaments"

    // Build local coordinate system (same for both, since parallel)
    Vector dir = seg_i.direction;
    Vector ref;
    if (std::abs(dir.x) < 0.9)
        ref = Vector{1, 0, 0};
    else
        ref = Vector{0, 1, 0};

    // e_w = ref x dir
    Vector e_w;
    e_w.x = ref.y * dir.z - ref.z * dir.y;
    e_w.y = ref.z * dir.x - ref.x * dir.z;
    e_w.z = ref.x * dir.y - ref.y * dir.x;
    double e_w_len = std::sqrt(e_w.x*e_w.x + e_w.y*e_w.y + e_w.z*e_w.z);
    if (e_w_len < 1e-15) return 0.0;
    e_w.x /= e_w_len; e_w.y /= e_w_len; e_w.z /= e_w_len;

    // e_h = dir x e_w
    Vector e_h;
    e_h.x = dir.y * e_w.z - dir.z * e_w.y;
    e_h.y = dir.z * e_w.x - dir.x * e_w.z;
    e_h.z = dir.x * e_w.y - dir.y * e_w.x;

    // Use 3-point Gauss (hardcoded) regardless of n_gauss for now
    const int ng = 3;
    const double gp[] = {-0.7745966692414834, 0., 0.7745966692414834};
    const double gw[] = {5./9., 8./9., 5./9.};

    double M_sum = 0.0;
    double w_sum = 0.0;

    for (int iw = 0; iw < ng; ++iw) {
      for (int ih = 0; ih < ng; ++ih) {
        // Gauss point in cross-section of seg_i
        double ow_i = seg_i.width  * 0.5 * gp[iw];
        double oh_i = seg_i.height * 0.5 * gp[ih];

        Vector ci;
        ci.x = seg_i.center.x + ow_i * e_w.x + oh_i * e_h.x;
        ci.y = seg_i.center.y + ow_i * e_w.y + oh_i * e_h.y;
        ci.z = seg_i.center.z + ow_i * e_w.z + oh_i * e_h.z;

        for (int jw = 0; jw < ng; ++jw) {
          for (int jh = 0; jh < ng; ++jh) {
            // Gauss point in cross-section of seg_j
            double ow_j = seg_j.width  * 0.5 * gp[jw];
            double oh_j = seg_j.height * 0.5 * gp[jh];

            Vector cj;
            cj.x = seg_j.center.x + ow_j * e_w.x + oh_j * e_h.x;
            cj.y = seg_j.center.y + ow_j * e_w.y + oh_j * e_h.y;
            cj.z = seg_j.center.z + ow_j * e_w.z + oh_j * e_h.z;

            // Filamentary Neumann mutual inductance between these two points
            // Create temporary filament segments at the Gauss points
            Segment fi{ci, dir, seg_i.length, 0, 0, 0};
            Segment fj{cj, dir, seg_j.length, 0, 0, 0};

            double Mij = MutualInductance(fi, fj);
            double wij = gw[iw] * gw[ih] * gw[jw] * gw[jh];
            M_sum += wij * Mij;
            w_sum += wij;
          }
        }
      }
    }

    return M_sum / w_sum;
}

RADIA_PEEC_HD inline double MutualInductance(const Segment& seg_i,
                                            const Segment& seg_j) {
    // Neumann integral for mutual inductance between two straight filaments
    //
    // M_ij = (mu_0 / 4*pi) * (d_i . d_j) * integral integral dt ds / |r_i(t) - r_j(s)|
    //
    // For parallel filaments (|d_i . d_j| > 0.999): analytical Rosa/Grover formula
    // For general case: 4-point Gauss quadrature

    // Direction dot product
    double dot = seg_i.direction.x * seg_j.direction.x +
                 seg_i.direction.y * seg_j.direction.y +
                 seg_i.direction.z * seg_j.direction.z;

    if (std::abs(dot) < 1e-10) return 0.0;  // Perpendicular filaments

    // Center-to-center vector
    double rx = seg_j.center.x - seg_i.center.x;
    double ry = seg_j.center.y - seg_i.center.y;
    double rz = seg_j.center.z - seg_i.center.z;

    double l_i = seg_i.length;
    double l_j = seg_j.length;

    // Check if filaments are nearly parallel
    if (std::abs(std::abs(dot) - 1.0) < 1e-3) {
        // Parallel filaments: use analytical Neumann/Rosa/Grover formula
        //
        // Reference: F. W. Grover, "Inductance Calculations", Dover, 1946
        //
        // M = (mu_0/(4*pi)) * [F(alpha, d) + F(beta, d) - F(gamma, d) - F(delta, d)]
        //
        // where F(x, d) = x * arsinh(x/d) - sqrt(x^2 + d^2)
        //   (F is an even function of x)
        //
        // alpha = (l_i + l_j)/2 + p,  beta = (l_i + l_j)/2 - p
        // gamma = (l_i - l_j)/2 + p,  delta = (l_j - l_i)/2 + p = -gamma + ... hmm
        //
        // Using exact derivation from double integration:
        //   b1 = l_i/2, a1 = -l_i/2 (filament i limits)
        //   b2 = p + l_j/2, a2 = p - l_j/2 (filament j limits shifted by axial offset p)
        //   M = (mu_0/(4*pi)) * [F(b1-a2) + F(a1-b2) - F(b1-b2) - F(a1-a2)]

        // Axial offset: projection of r (center-to-center) onto seg_i direction
        double p = rx * seg_i.direction.x + ry * seg_i.direction.y + rz * seg_i.direction.z;

        // Perpendicular distance: d_perp = |r - p*d_i|
        double px = p * seg_i.direction.x;
        double py = p * seg_i.direction.y;
        double pz = p * seg_i.direction.z;
        double dpx = rx - px;
        double dpy = ry - py;
        double dpz = rz - pz;
        double d_perp = std::sqrt(dpx*dpx + dpy*dpy + dpz*dpz);

        if (d_perp < 1e-15) {
            // Collinear filaments - use Gauss quadrature (falls through below)
        } else {
            // Following FastMaxwell (calcaoneoverr.h lines 859-920):
            // Project seg_j's endpoints onto seg_i's axis direction.
            // For same-direction (dot=+1): a2 < b2 (normal order)
            // For anti-parallel (dot=-1): a2 > b2 (reversed order)
            // The four-term formula naturally produces signed M:
            //   positive for same-direction, negative for anti-parallel.
            //
            // F(x, d) = x * arsinh(x/d) - sqrt(x^2 + d^2)
            // F is even in x, so swapping a2/b2 flips the sign of M.
            // Reference: FastMaxwell mut_rect() = -F(), same formula.
            //
            // arsinh is evaluated directly.  The algebraically identical
            // log((x + sqrt(x^2 + d^2)) / d) cancels catastrophically for
            // x < 0: the sum loses every digit once d < |x| * sqrt(2 * eps),
            // then rounds to exactly 0 and the log returns -inf, so M comes
            // back +inf.  Measured 2026-09-20 on two touching, collinear
            // 10 mm filaments of a tapered beak fin at d_perp = 1.88e-10 m
            // (onset 2.11e-10 m): the log form gave M = inf, arsinh gives
            // 1.3869e-09 H.  The d_perp < 1e-15 guard below is an absolute
            // length and sits five orders of magnitude under that onset, so
            // it never fired.
            auto F = [](double x, double d) -> double {
                double x2d2 = x*x + d*d;
                return x * std::asinh(x / d) - std::sqrt(x2d2);
            };

            // Filament i: from a1 to b1 along dir_i
            double b1 = l_i / 2.0;
            double a1 = -l_i / 2.0;
            // Filament j: endpoint projections onto dir_i
            //   seg_j endpoint "loc0" = center_j - (l_j/2)*dir_j
            //   projection onto dir_i = p - (l_j/2)*dot
            //   seg_j endpoint "loc1" = center_j + (l_j/2)*dir_j
            //   projection onto dir_i = p + (l_j/2)*dot
            double a2 = p - (l_j / 2.0) * dot;  // loc0 projection
            double b2 = p + (l_j / 2.0) * dot;  // loc1 projection

            double M = (PEEC_MU_0 * PEEC_INV_FOUR_PI) *
                       (F(b1 - a2, d_perp) + F(a1 - b2, d_perp) -
                        F(b1 - b2, d_perp) - F(a1 - a2, d_perp));

            return M;  // Signed: positive for same-dir, negative for anti-parallel
        }
    }

    // Check if segments are close (use fourfil for near-field)
    double r_dist = std::sqrt(rx*rx + ry*ry + rz*rz);
    double max_cs = std::fmax(std::fmax(seg_i.width, seg_i.height), std::fmax(seg_j.width, seg_j.height));
    if (r_dist < 3.0 * max_cs && max_cs > 1e-15) {
        // Near-field: use recursive fourfil subdivision
        return MutualInductanceFourfil<2>(seg_i, seg_j);
    }

    // General case: 8-point Gauss-Legendre quadrature
    const double gp[] = {
        -0.9602898564975363, -0.7966664774136267,
        -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,
         0.7966664774136267,  0.9602898564975363
    };
    const double gw[] = {
         0.1012285362903763,  0.2223810344533745,
         0.3137066458778873,  0.3626837833783620,
         0.3626837833783620,  0.3137066458778873,
         0.2223810344533745,  0.1012285362903763
    };
    static const int ng = 8;

    double sum = 0.0;
    for (int ki = 0; ki < ng; ++ki) {
        double ti = gp[ki] * (l_i / 2.0);
        double xi = seg_i.center.x + ti * seg_i.direction.x;
        double yi = seg_i.center.y + ti * seg_i.direction.y;
        double zi = seg_i.center.z + ti * seg_i.direction.z;

        for (int kj = 0; kj < ng; ++kj) {
            double tj = gp[kj] * (l_j / 2.0);
            double xj = seg_j.center.x + tj * seg_j.direction.x;
            double yj = seg_j.center.y + tj * seg_j.direction.y;
            double zj = seg_j.center.z + tj * seg_j.direction.z;

            double ddx = xi - xj;
            double ddy = yi - yj;
            double ddz = zi - zj;
            double dist = std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz);

            if (dist > 1e-15) {
                sum += gw[ki] * gw[kj] / dist;
            }
        }
    }

    // Scale: integral was over [-1,1]x[-1,1], actual limits are [-l/2,l/2]
    // Jacobian: (l_i/2) * (l_j/2)
    // dot = d_hat_i . d_hat_j (signed cosine, like FastMaxwell's 'cose')
    // M = (mu_0/4pi) * dot * ∫∫ 1/|r| dt ds  (Neumann formula)
    return (PEEC_MU_0 * PEEC_INV_FOUR_PI) * dot * sum * (l_i / 2.0) * (l_j / 2.0);
}

template<int Depth>
RADIA_PEEC_HD inline double MutualInductanceFourfil(const Segment& seg_i, const Segment& seg_j) {
    // Recursive fourfil subdivision for near-field mutual inductance.
    // Each filament is split into 2x2 cross-section sub-filaments.
    // M = average of all 4 sub-filament pair mutual inductances.
    //
    // Reference: A. E. Ruehli, "Inductance Calculations in a Complex
    //   Integrated Circuit Environment", IBM J. Res. Dev., 1972.
    // Also: FastMaxwell src/calcaoneoverr.h fourfil() approach.

    if constexpr (Depth == 0) {
        // Base case: compute mutual inductance via 8-point Gauss quadrature
        double dot = seg_i.direction.x * seg_j.direction.x +
                     seg_i.direction.y * seg_j.direction.y +
                     seg_i.direction.z * seg_j.direction.z;
        if (std::abs(dot) < 1e-10) return 0.0;

        double l_i = seg_i.length;
        double l_j = seg_j.length;

        const double gp[] = {
            -0.9602898564975363, -0.7966664774136267,
            -0.5255324099163290, -0.1834346424956498,
             0.1834346424956498,  0.5255324099163290,
             0.7966664774136267,  0.9602898564975363
        };
        const double gw[] = {
             0.1012285362903763,  0.2223810344533745,
             0.3137066458778873,  0.3626837833783620,
             0.3626837833783620,  0.3137066458778873,
             0.2223810344533745,  0.1012285362903763
        };

        double sum = 0.0;
        for (int ki = 0; ki < 8; ++ki) {
            double ti = gp[ki] * (l_i / 2.0);
            double xi = seg_i.center.x + ti * seg_i.direction.x;
            double yi = seg_i.center.y + ti * seg_i.direction.y;
            double zi = seg_i.center.z + ti * seg_i.direction.z;
            for (int kj = 0; kj < 8; ++kj) {
                double tj = gp[kj] * (l_j / 2.0);
                double xj = seg_j.center.x + tj * seg_j.direction.x;
                double yj = seg_j.center.y + tj * seg_j.direction.y;
                double zj = seg_j.center.z + tj * seg_j.direction.z;
                double ddx = xi - xj; double ddy = yi - yj; double ddz = zi - zj;
                double dist = std::sqrt(ddx*ddx + ddy*ddy + ddz*ddz);
                if (dist > 1e-15) sum += gw[ki] * gw[kj] / dist;
            }
        }
        // dot = d_hat_i . d_hat_j (signed cosine, like FastMaxwell's 'cose')
        return (PEEC_MU_0 * PEEC_INV_FOUR_PI) * dot * sum * (l_i / 2.0) * (l_j / 2.0);
    } else {
        // Build local coordinate system for cross-section subdivision.
        // We need two vectors perpendicular to the filament direction.
        // Use the segment's width/height axes (approximate from direction).

        auto make_perp_axes = [](const Vector& dir, Vector& u, Vector& v) {
            // Find a vector not parallel to dir
            Vector ref;
            if (std::fabs(dir.x) < 0.9) { ref.x = 1; ref.y = 0; ref.z = 0; }
            else { ref.x = 0; ref.y = 1; ref.z = 0; }
            // u = dir × ref (normalized)
            u.x = dir.y * ref.z - dir.z * ref.y;
            u.y = dir.z * ref.x - dir.x * ref.z;
            u.z = dir.x * ref.y - dir.y * ref.x;
            double norm_u = std::sqrt(u.x*u.x + u.y*u.y + u.z*u.z);
            u.x /= norm_u; u.y /= norm_u; u.z /= norm_u;
            // v = dir × u
            v.x = dir.y * u.z - dir.z * u.y;
            v.y = dir.z * u.x - dir.x * u.z;
            v.z = dir.x * u.y - dir.y * u.x;
        };

        // Create 4 sub-filaments for seg_j (2x2 subdivision of cross-section)
        Vector u_j, v_j;
        make_perp_axes(seg_j.direction, u_j, v_j);

        double half_w = seg_j.width / 4.0;   // offset = w/4 from center
        double half_h = seg_j.height / 4.0;

        double M_sum = 0.0;
        for (int iw = -1; iw <= 1; iw += 2) {
            for (int ih = -1; ih <= 1; ih += 2) {
                Segment sub_j = seg_j;
                sub_j.width = seg_j.width / 2.0;
                sub_j.height = seg_j.height / 2.0;
                sub_j.center.x = seg_j.center.x + iw * half_w * u_j.x + ih * half_h * v_j.x;
                sub_j.center.y = seg_j.center.y + iw * half_w * u_j.y + ih * half_h * v_j.y;
                sub_j.center.z = seg_j.center.z + iw * half_w * u_j.z + ih * half_h * v_j.z;

                M_sum += MutualInductanceFourfil<Depth-1>(seg_i, sub_j);
            }
        }

        return M_sum / 4.0;  // Average over 4 sub-filaments
    }
}

RADIA_PEEC_HD inline double entry(const Segment* segments, int i, int j) {
    // Match CPU index ordering for oriented near-field quadrature.
    const Segment& a = segments[i < j ? i : j];
    const Segment& b = segments[i < j ? j : i];
    if (i == j) return SelfInductance(a);
    const double dot = a.direction.x*b.direction.x + a.direction.y*b.direction.y +
                       a.direction.z*b.direction.z;
    if (a.parent_segment >= 0 && a.parent_segment == b.parent_segment &&
        std::abs(std::abs(dot)-1.) < 1.e-3 &&
        a.cross_section_type == CrossSectionType::RECTANGULAR &&
        a.width > 1.e-15 && a.height > 1.e-15)
        return MutualInductanceRectBar(a, b, 3);
    return MutualInductance(a, b);
}

} // namespace radia_peec_filament

#undef RADIA_PEEC_HD
