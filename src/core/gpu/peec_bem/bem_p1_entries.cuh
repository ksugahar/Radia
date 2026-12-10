#pragma once
#include <cmath>
#include <cstddef>
#include <cstdint>

#if defined(__CUDACC__)
#define RADIA_BEM_HD __host__ __device__
#else
#define RADIA_BEM_HD
#endif

namespace radia_bem_device {
constexpr double PI = 3.14159265358979323846;

RADIA_BEM_HD inline void p2_basis(double xi, double eta, double N[6]) {
    double L0 = 1.0 - xi - eta, L1 = xi, L2 = eta;
    N[0] = L0 * (2.0 * L0 - 1.0);
    N[1] = L1 * (2.0 * L1 - 1.0);
    N[2] = L2 * (2.0 * L2 - 1.0);
    N[3] = 4.0 * L0 * L1;
    N[4] = 4.0 * L1 * L2;
    N[5] = 4.0 * L0 * L2;
}

RADIA_BEM_HD inline void p2_basis_grad(double xi, double eta,
                          double dN_dxi[6], double dN_deta[6]) {
    double L0 = 1.0 - xi - eta, L1 = xi, L2 = eta;
    dN_dxi[0]  = -(4.0 * L0 - 1.0);
    dN_deta[0] = -(4.0 * L0 - 1.0);
    dN_dxi[1]  =  (4.0 * L1 - 1.0);
    dN_deta[1] = 0.0;
    dN_dxi[2]  = 0.0;
    dN_deta[2] =  (4.0 * L2 - 1.0);
    dN_dxi[3]  = 4.0 * (L0 - L1);
    dN_deta[3] = -4.0 * L1;
    dN_dxi[4]  = 4.0 * L2;
    dN_deta[4] = 4.0 * L1;
    dN_dxi[5]  = -4.0 * L2;
    dN_deta[5] = 4.0 * (L0 - L2);
}

RADIA_BEM_HD inline void p2_geom(const double* p2, double xi, double eta,
                    double r[3], double* J_out, double n_hat[3]) {
    double N[6], dNxi[6], dNeta[6];
    p2_basis(xi, eta, N);
    p2_basis_grad(xi, eta, dNxi, dNeta);
    double r_local[3] = {0, 0, 0};
    double dxi[3]  = {0, 0, 0};
    double deta[3] = {0, 0, 0};
    for (int k = 0; k < 6; ++k) {
        for (int d = 0; d < 3; ++d) {
            double pk = p2[k * 3 + d];
            r_local[d] += N[k]    * pk;
            dxi[d]     += dNxi[k] * pk;
            deta[d]    += dNeta[k] * pk;
        }
    }
    r[0] = r_local[0]; r[1] = r_local[1]; r[2] = r_local[2];
    // Cross product dxi x deta
    double cx = dxi[1] * deta[2] - dxi[2] * deta[1];
    double cy = dxi[2] * deta[0] - dxi[0] * deta[2];
    double cz = dxi[0] * deta[1] - dxi[1] * deta[0];
    double J = std::sqrt(cx*cx + cy*cy + cz*cz);
    *J_out = J;
    if (n_hat) {
        double inv = (J > 0) ? 1.0 / J : 0.0;
        n_hat[0] = cx * inv;
        n_hat[1] = cy * inv;
        n_hat[2] = cz * inv;
    }
}

RADIA_BEM_HD inline int perm_parity_sign(int p0, int p1, int p2) {
    if ((p0==0 && p1==1 && p2==2) || (p0==1 && p1==2 && p2==0) ||
        (p0==2 && p1==0 && p2==1)) return +1;
    return -1;
}

RADIA_BEM_HD inline void permute_p2(const double* p2_in, int p0, int p1, int p2,
                       double p2_out[18]) {
    int corners[3] = {p0, p1, p2};
    for (int k = 0; k < 3; ++k) {
        int src = corners[k];
        for (int d = 0; d < 3; ++d) p2_out[k*3 + d] = p2_in[src*3 + d];
    }
    // mid-edge between corners (a, b) (a < b) maps to:
    //   (0, 1) -> 3
    //   (1, 2) -> 4
    //   (0, 2) -> 5
    auto old_mid_idx = [](int a, int b) -> int {
        int lo = (a < b ? a : b), hi = (a < b ? b : a);
        if (lo == 0 && hi == 1) return 3;
        if (lo == 1 && hi == 2) return 4;
        if (lo == 0 && hi == 2) return 5;
        return -1;
    };
    for (int k = 0; k < 3; ++k) {
        int a = corners[k], b = corners[(k + 1) % 3];
        int src = old_mid_idx(a, b);
        for (int d = 0; d < 3; ++d) p2_out[(3 + k)*3 + d] = p2_in[src*3 + d];
    }
}

RADIA_BEM_HD inline int find_shared(const int64_t* tri_a, const int64_t* tri_b,
                        int la_arr[3], int lb_arr[3]) {
    int n = 0;
    for (int la = 0; la < 3; ++la) {
        for (int lb = 0; lb < 3; ++lb) {
            if (tri_a[la] == tri_b[lb]) {
                la_arr[n] = la; lb_arr[n] = lb;
                ++n;
            }
        }
    }
    return n;
}

RADIA_BEM_HD inline void accumulate_pair_quadpt(double xi_a, double eta_a,
                                   double xi_b, double eta_b,
                                   double weight,
                                   const double* p2a, const double* p2b,
                                   double sl_out[9], double dl_out[9]) {
    double r_a[3], r_b[3], n_hat_b[3];
    double J_a, J_b;
    p2_geom(p2a, xi_a, eta_a, r_a, &J_a, nullptr);
    p2_geom(p2b, xi_b, eta_b, r_b, &J_b, n_hat_b);

    double dx = r_a[0] - r_b[0];
    double dy = r_a[1] - r_b[1];
    double dz = r_a[2] - r_b[2];
    double r2 = dx*dx + dy*dy + dz*dz;
    if (r2 < 1e-300) r2 = 1e-300;
    double r = std::sqrt(r2);

    double L0_a = 1.0 - xi_a - eta_a;
    double L1_a = xi_a;
    double L2_a = eta_a;
    double L0_b = 1.0 - xi_b - eta_b;
    double L1_b = xi_b;
    double L2_b = eta_b;
    double La[3] = {L0_a, L1_a, L2_a};
    double Lb[3] = {L0_b, L1_b, L2_b};

    double JaJb = J_a * J_b;
    double w_sl = weight * JaJb / (4.0 * PI * r);

    double dot_n = dx * n_hat_b[0] + dy * n_hat_b[1] + dz * n_hat_b[2];
    double w_dl = weight * JaJb * dot_n / (4.0 * PI * r2 * r);

    for (int i = 0; i < 3; ++i) {
        double LiA_sl = w_sl * La[i];
        double LiA_dl = w_dl * La[i];
        for (int j = 0; j < 3; ++j) {
            sl_out[i * 3 + j] += LiA_sl * Lb[j];
            dl_out[i * 3 + j] += LiA_dl * Lb[j];
        }
    }
}

struct PairBlock {
    double SL[9], DL[9];
};

struct RegularRule {
    const double* xi;
    const double* eta;
    const double* w;
    int count;
};

struct SSQuad {
    const double* xi_a;
    const double* eta_a;
    const double* xi_b;
    const double* eta_b;
    const double* w;
    int count;
    RADIA_BEM_HD int n() const { return count; }
};

struct Support {
    int triangle, local;
};

struct P1Entries {
    const int64_t* triangles;
    const double* nodes;
    const double* tri_centroid;
    const double* tri_diam;
    const int* support_offsets;
    const Support* supports;
    RegularRule near_rule, mid_rule, far_rule;
    SSQuad ss_cv, ss_ce, ss_id;

    RADIA_BEM_HD PairBlock ComputePair(int a,int b) const {
        const int64_t* Va=&triangles[size_t(a)*3];
        const int64_t* Vb=&triangles[size_t(b)*3];
        const double* p2a=&nodes[size_t(a)*18];
        const double* p2b=&nodes[size_t(b)*18];
        int la_arr[3], lb_arr[3];
        int n_sh = find_shared(Va, Vb, la_arr, lb_arr);

        double SL_block[9] = {0,0,0,0,0,0,0,0,0};
        double DL_block[9] = {0,0,0,0,0,0,0,0,0};
        int parity_sign_b = +1;  // for DL only

        if (n_sh == 0) {
            // Regular: dispatch to far/mid/near rule by admissibility.
            double cx = tri_centroid[(size_t)a*3]   - tri_centroid[(size_t)b*3];
            double cy = tri_centroid[(size_t)a*3+1] - tri_centroid[(size_t)b*3+1];
            double cz = tri_centroid[(size_t)a*3+2] - tri_centroid[(size_t)b*3+2];
            double d_centroid = std::sqrt(cx*cx + cy*cy + cz*cz);
            double diam_sum = tri_diam[a] + tri_diam[b];

            const RegularRule& rule =
                d_centroid > 4.0 * diam_sum ? far_rule :
                d_centroid > 2.0 * diam_sum ? mid_rule : near_rule;
            for (int i = 0; i < rule.count; ++i) {
                for (int j = 0; j < rule.count; ++j) {
                    accumulate_pair_quadpt(rule.xi[i], rule.eta[i],
                                           rule.xi[j], rule.eta[j],
                                           rule.w[i] * rule.w[j], p2a, p2b,
                                           SL_block, DL_block);
                }
            }
        } else {
            // Singular pair: pick SS rule + permutation
            int pa[3], pb[3];
            const SSQuad* qss = nullptr;
            int perm_la_to_orig[3], perm_lb_to_orig[3];

            if (n_sh == 1) {
                int la = la_arr[0], lb = lb_arr[0];
                pa[0] = la; pa[1] = (la + 1) % 3; pa[2] = (la + 2) % 3;
                pb[0] = lb; pb[1] = (lb + 1) % 3; pb[2] = (lb + 2) % 3;
                qss = &ss_cv;
            } else if (n_sh == 2) {
                int la0 = la_arr[0], lb0 = lb_arr[0];
                int la1 = la_arr[1], lb1 = lb_arr[1];
                int apex_a = 0 + 1 + 2 - la0 - la1;
                int apex_b = 0 + 1 + 2 - lb0 - lb1;
                pa[0] = la0; pa[1] = la1; pa[2] = apex_a;
                pb[0] = lb0; pb[1] = lb1; pb[2] = apex_b;
                qss = &ss_ce;
            } else {  // n_sh == 3 identical
                int perm_b_canon[3] = {-1, -1, -1};
                for (int k = 0; k < 3; ++k) {
                    perm_b_canon[la_arr[k]] = lb_arr[k];
                }
                pa[0] = 0; pa[1] = 1; pa[2] = 2;
                pb[0] = perm_b_canon[0]; pb[1] = perm_b_canon[1]; pb[2] = perm_b_canon[2];
                qss = &ss_id;
            }

            for (int k = 0; k < 3; ++k) {
                perm_la_to_orig[k] = pa[k];
                perm_lb_to_orig[k] = pb[k];
            }
            parity_sign_b = perm_parity_sign(pb[0], pb[1], pb[2]);

            double p2a_perm[18], p2b_perm[18];
            permute_p2(p2a, pa[0], pa[1], pa[2], p2a_perm);
            permute_p2(p2b, pb[0], pb[1], pb[2], p2b_perm);

            int n_quad = qss->n();
            for (int q = 0; q < n_quad; ++q) {
                accumulate_pair_quadpt(qss->xi_a[q], qss->eta_a[q],
                                        qss->xi_b[q], qss->eta_b[q],
                                        qss->w[q], p2a_perm, p2b_perm,
                                        SL_block, DL_block);
            }

            // DL gets parity sign correction (SL invariant under winding)
            if (parity_sign_b == -1) {
                for (int k = 0; k < 9; ++k) DL_block[k] = -DL_block[k];
            }

            // Un-permute the 3x3 block:
            //  block_perm[i_perm, j_perm] -> SL_orig[pa[i_perm], pb[j_perm]]
            double SL_orig[9] = {0,0,0,0,0,0,0,0,0};
            double DL_orig[9] = {0,0,0,0,0,0,0,0,0};
            for (int i_p = 0; i_p < 3; ++i_p) {
                for (int j_p = 0; j_p < 3; ++j_p) {
                    SL_orig[perm_la_to_orig[i_p] * 3 + perm_lb_to_orig[j_p]]
                        = SL_block[i_p * 3 + j_p];
                    DL_orig[perm_la_to_orig[i_p] * 3 + perm_lb_to_orig[j_p]]
                        = DL_block[i_p * 3 + j_p];
                }
            }
            for (int k = 0; k < 9; ++k) {
                SL_block[k] = SL_orig[k];
                DL_block[k] = DL_orig[k];
            }
        }

        PairBlock out;
        for (int k = 0; k < 9; ++k) { out.SL[k] = SL_block[k]; out.DL[k] = DL_block[k]; }
        return out;
    }

    template<bool DoubleLayer>
    RADIA_BEM_HD double entry(int i, int j) const {
        double value = 0.0;
        for (int k = support_offsets[i]; k < support_offsets[i+1]; ++k) {
            const Support a = supports[k];
            for (int l = support_offsets[j]; l < support_offsets[j+1]; ++l) {
                const Support b = supports[l];
                const PairBlock pair = ComputePair(a.triangle, b.triangle);
                value += (DoubleLayer ? pair.DL : pair.SL)[3*a.local+b.local];
            }
        }
        return value;
    }
};

}  // namespace radia_bem_device

#undef RADIA_BEM_HD
