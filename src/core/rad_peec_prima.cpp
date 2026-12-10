// PRIMA reduction of a dense branch PEEC port model (see rad_peec_prima.h).
#include "rad_peec_prima.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#ifdef HAVE_LAPACK
#include "rad_blas.h"
#if defined(RADIA_BLAS_MKL)
#include <mkl_lapack.h>
#define RADIA_PRIMA_POTRF dpotrf_
#define RADIA_PRIMA_POTRS dpotrs_
#define RADIA_PRIMA_SYEV dsyev_
#elif defined(RADIA_BLAS_NVPL)
#include <nvpl_lapack.h>
#define RADIA_PRIMA_POTRF NVPL_LAPACK_dpotrf
#define RADIA_PRIMA_POTRS NVPL_LAPACK_dpotrs
#define RADIA_PRIMA_SYEV NVPL_LAPACK_dsyev
#endif
#endif

namespace radia {
namespace peec_prima {
namespace {

using Vec = std::vector<double>;

double Dot(const Vec& a, const Vec& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}
double Norm(const Vec& a) { return std::sqrt(Dot(a, a)); }

void Validate(const PortModelInput& in) {
    const std::size_t N = in.n_branch;
    if (N == 0) throw std::invalid_argument("peec_prima: no branches");
    if (in.L.size() != N * N) throw std::invalid_argument("peec_prima: L must be n_branch x n_branch");
    if (in.R.size() != N) throw std::invalid_argument("peec_prima: R must have n_branch entries");
    if (in.branch_nodes.size() != 2 * N)
        throw std::invalid_argument("peec_prima: branch_nodes must be n_branch x 2");
    for (std::size_t i = 0; i < N; ++i) {
        if (!(std::isfinite(in.R[i]) && in.R[i] > 0.0))
            throw std::invalid_argument("peec_prima: R[" + std::to_string(i) + "] must be finite and > 0");
        for (std::size_t j = 0; j < N; ++j) {
            const double v = in.L[i * N + j];
            if (!std::isfinite(v)) throw std::invalid_argument("peec_prima: L has a non-finite entry");
            if (v != in.L[j * N + i])
                throw std::invalid_argument("peec_prima: L is not exactly symmetric at ("
                                            + std::to_string(i) + ", " + std::to_string(j) + ")");
        }
    }
    const auto nn = static_cast<long long>(in.n_nodes);
    for (std::size_t b = 0; b < N; ++b) {
        const int u = in.branch_nodes[2 * b], v = in.branch_nodes[2 * b + 1];
        if (u < 0 || v < 0 || u >= nn || v >= nn)
            throw std::invalid_argument("peec_prima: branch " + std::to_string(b) + " node out of range");
        if (u == v) throw std::invalid_argument("peec_prima: branch " + std::to_string(b) + " is a self-loop");
    }
    if (in.port_plus.empty() || in.port_plus.size() != in.port_minus.size())
        throw std::invalid_argument("peec_prima: need >= 1 port with matching plus/minus lists");
    for (std::size_t p = 0; p < in.port_plus.size(); ++p) {
        const int a = in.port_plus[p], c = in.port_minus[p];
        if (a < 0 || c < 0 || a >= nn || c >= nn || a == c)
            throw std::invalid_argument("peec_prima: port " + std::to_string(p) + " has invalid nodes");
    }
}

}  // namespace

#ifndef HAVE_LAPACK
ReducedModel Reduce(const PortModelInput&, std::size_t, double) {
    throw std::runtime_error("peec_prima::Reduce requires LAPACK (build without HAVE_LAPACK)");
}
#else

ReducedModel Reduce(const PortModelInput& in, std::size_t order, double s0) {
    Validate(in);
    if (order == 0) throw std::invalid_argument("peec_prima: order must be >= 1");
    if (!(std::isfinite(s0) && s0 >= 0.0))
        throw std::invalid_argument("peec_prima: expansion point s0 must be real, finite and >= 0");

    const std::size_t N = in.n_branch;
    const int ground = in.port_minus[0];
    std::vector<int> idx(in.n_nodes, -1);
    std::size_t nr = 0;
    for (std::size_t k = 0; k < in.n_nodes; ++k)
        if (static_cast<int>(k) != ground) idx[k] = static_cast<int>(nr++);
    const std::size_t dim = N + nr;
    const std::size_t P = in.port_plus.size();
    if (order > dim) order = dim;

    // Branch ends in reduced node numbering (-1 = ground): A[u, b] = -1, A[v, b] = +1.
    std::vector<int> bu(N), bv(N);
    for (std::size_t b = 0; b < N; ++b) {
        bu[b] = idx[in.branch_nodes[2 * b]];
        bv[b] = idx[in.branch_nodes[2 * b + 1]];
    }
    auto apply_At = [&](const double* V, double* out) {   // out(N) = A^T V
        for (std::size_t b = 0; b < N; ++b)
            out[b] = (bv[b] >= 0 ? V[bv[b]] : 0.0) - (bu[b] >= 0 ? V[bu[b]] : 0.0);
    };
    auto apply_A = [&](const double* I, double* out) {    // out(nr) = A I
        std::fill(out, out + nr, 0.0);
        for (std::size_t b = 0; b < N; ++b) {
            if (bv[b] >= 0) out[bv[b]] += I[b];
            if (bu[b] >= 0) out[bu[b]] -= I[b];
        }
    };
    auto apply_L = [&](const double* x, double* out) {
        const auto branches = static_cast<int>(N);
        cblas_dgemv(CblasRowMajor, CblasNoTrans, branches, branches,
                    1.0, in.L.data(), branches, x, 1, 0.0, out, 1);
    };

    // Full magnetic energy admission: L itself must be positive definite.
    // The reduced-E check below cannot see an energy hole of L that the
    // Krylov basis misses (e.g. a zero-incidence loop with negative energy).
    int n = static_cast<int>(N), info = 0;
    char uplo = 'L';
    {
        std::vector<double> Lc(in.L);
        RADIA_PRIMA_POTRF(&uplo, &n, Lc.data(), &n, &info);
        if (info != 0)
            throw std::runtime_error("peec_prima: L is not positive definite (full magnetic energy "
                                     "not admissible, dpotrf info " + std::to_string(info) + ")");
    }

    // Cholesky of K = R + s0 L (symmetric, so the row-major buffer is its own transpose).
    std::vector<double> K(N * N);
    for (std::size_t i = 0; i < N * N; ++i) K[i] = s0 * in.L[i];
    for (std::size_t i = 0; i < N; ++i) K[i * N + i] += in.R[i];
    RADIA_PRIMA_POTRF(&uplo, &n, K.data(), &n, &info);
    if (info != 0)
        throw std::runtime_error("peec_prima: R + s0 L is not positive definite (dpotrf info "
                                 + std::to_string(info) + ")");

    // Schur complement S = A K^{-1} A^T through Y = K^{-1} A^T (column-major N x nr).
    std::vector<double> Y(N * nr, 0.0);
    for (std::size_t b = 0; b < N; ++b) {
        if (bv[b] >= 0) Y[b + N * bv[b]] += 1.0;
        if (bu[b] >= 0) Y[b + N * bu[b]] -= 1.0;
    }
    int nrhs = static_cast<int>(nr);
    if (nr == 0) throw std::invalid_argument("peec_prima: the model has no non-ground node");
    RADIA_PRIMA_POTRS(&uplo, &n, &nrhs, K.data(), &n, Y.data(), &n, &info);
    if (info != 0) throw std::runtime_error("peec_prima: dpotrs info " + std::to_string(info));
    std::vector<double> S(nr * nr, 0.0);
    for (std::size_t c = 0; c < nr; ++c) {
        const double* y = Y.data() + N * c;
        double* s = S.data() + nr * c;
        for (std::size_t b = 0; b < N; ++b) {
            if (bv[b] >= 0) s[bv[b]] += y[b];
            if (bu[b] >= 0) s[bu[b]] -= y[b];
        }
    }
    int m = static_cast<int>(nr);
    RADIA_PRIMA_POTRF(&uplo, &m, S.data(), &m, &info);
    if (info != 0)
        throw std::runtime_error("peec_prima: Schur complement A K^-1 A^T is not positive definite "
                                 "(dpotrf info " + std::to_string(info)
                                 + "); is the branch graph connected?");

    // Dense setup benefits from the caller's thread budget. The dependent
    // Krylov steps repeatedly stream large matrices and do not need a team.
    struct SerialKrylovBlas {
        int previous = radia_blas_set_num_threads_local(1);
        ~SerialKrylovBlas() { radia_blas_set_num_threads_local(previous); }
    } krylov_threads;

    double worst_residual = 0.0;
    // Solve M w = [f; g], M = [[K, A^T], [A, 0]], with one refinement step when needed.
    auto saddle_once = [&](const Vec& rhs, Vec& w) {
        Vec t(rhs.begin(), rhs.begin() + N);
        int one = 1;
        RADIA_PRIMA_POTRS(&uplo, &n, &one, K.data(), &n, t.data(), &n, &info);   // K^-1 f
        if (info != 0) throw std::runtime_error("peec_prima: dpotrs info " + std::to_string(info));
        Vec Vn(nr);
        apply_A(t.data(), Vn.data());
        for (std::size_t r = 0; r < nr; ++r) Vn[r] -= rhs[N + r];
        RADIA_PRIMA_POTRS(&uplo, &m, &one, S.data(), &m, Vn.data(), &m, &info);
        if (info != 0) throw std::runtime_error("peec_prima: dpotrs info " + std::to_string(info));
        // Recover I = K^-1 f - (K^-1 A^T) V using the lift from Schur assembly.
        cblas_dgemv(CblasRowMajor, CblasTrans, m, n, -1.0, Y.data(), n,
                    Vn.data(), 1, 1.0, t.data(), 1);
        w.resize(dim);
        std::copy(t.begin(), t.end(), w.begin());
        std::copy(Vn.begin(), Vn.end(), w.begin() + N);
    };
    auto residual = [&](const Vec& w, const Vec& rhs, Vec& r) {   // r = rhs - M w
        r.assign(dim, 0.0);
        Vec Lw(N), AtV(N), Aw(nr);
        apply_L(w.data(), Lw.data());
        apply_At(w.data() + N, AtV.data());
        apply_A(w.data(), Aw.data());
        for (std::size_t b = 0; b < N; ++b)
            r[b] = rhs[b] - (in.R[b] * w[b] + s0 * Lw[b] + AtV[b]);
        for (std::size_t k = 0; k < nr; ++k) r[N + k] = rhs[N + k] - Aw[k];
    };
    auto solve_saddle = [&](const Vec& rhs) {
        Vec w, r, dw;
        saddle_once(rhs, w);
        residual(w, rhs, r);
        const double rn = Norm(rhs);
        double rel = Norm(r) / std::max(rn, std::numeric_limits<double>::min());
        if (rel > 1e-12) {
            saddle_once(r, dw);
            for (std::size_t i = 0; i < dim; ++i) w[i] += dw[i];
            residual(w, rhs, r);
            rel = Norm(r) / std::max(rn, std::numeric_limits<double>::min());
        }
        if (!(rel <= RELATIVE_LIMIT))
            throw std::runtime_error("peec_prima: shifted saddle solve true residual "
                                     + std::to_string(rel) + " exceeds 1e-6");
        worst_residual = std::max(worst_residual, rel);
        return w;
    };
    // (G + s0 E)^{-1} r with G + s0 E = diag(I, -I) M.
    auto solve_pencil = [&](Vec r) {
        for (std::size_t k = N; k < dim; ++k) r[k] = -r[k];
        return solve_saddle(r);
    };

    // Port columns of B = [0; P] in reduced numbering.
    std::vector<Vec> Bcol(P, Vec(dim, 0.0));
    for (std::size_t p = 0; p < P; ++p) {
        if (idx[in.port_plus[p]] >= 0) Bcol[p][N + idx[in.port_plus[p]]] += 1.0;
        if (idx[in.port_minus[p]] >= 0) Bcol[p][N + idx[in.port_minus[p]]] -= 1.0;
    }

    // Block Arnoldi, one column at a time (band form): candidates are the
    // start block and then the operator applied to each accepted column in
    // order; Gram-Schmidt twice; a candidate whose remainder falls below
    // DEFLATION of its own norm is deflated.
    constexpr double DEFLATION = 1e-10;
    ReducedModel out;
    std::vector<Vec> basis;
    auto accept = [&](Vec w, int source) {
        const double before = Norm(w);
        if (!(before > 0.0)) { out.deflated.push_back(source); return; }
        for (int pass = 0; pass < 2; ++pass)
            for (const Vec& v : basis) {
                const double h = Dot(w, v);
                for (std::size_t i = 0; i < dim; ++i) w[i] -= h * v[i];
            }
        const double after = Norm(w);
        if (after <= DEFLATION * before) { out.deflated.push_back(source); return; }
        for (double& x : w) x /= after;
        basis.push_back(std::move(w));
    };
    for (std::size_t p = 0; p < P; ++p)
        accept(solve_pencil(Bcol[p]), -1 - static_cast<int>(p));
    if (basis.size() > order)
        throw std::invalid_argument("peec_prima: order " + std::to_string(order)
                                    + " is below the independent port start-block rank "
                                    + std::to_string(basis.size()));
    for (std::size_t j = 0; j < basis.size() && basis.size() < order; ++j) {
        Vec Ev(dim, 0.0);
        apply_L(basis[j].data(), Ev.data());
        accept(solve_pencil(Ev), static_cast<int>(j));
    }
    const std::size_t q = basis.size();
    if (q == 0) throw std::runtime_error("peec_prima: empty Krylov basis (zero port excitation)");

    // Congruence projection.
    out.q = q; out.n_ports = P; out.n_full = dim;
    out.V.assign(dim * q, 0.0);
    for (std::size_t c = 0; c < q; ++c)
        for (std::size_t i = 0; i < dim; ++i) out.V[i * q + c] = basis[c][i];
    // E has only a branch block. Apply L to all current columns together.
    const auto reduced_dim = static_cast<int>(q);
    Vec EV(N * q);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, reduced_dim, n,
                1.0, in.L.data(), n, out.V.data(), reduced_dim,
                0.0, EV.data(), reduced_dim);
    out.E.resize(q * q);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans,
                reduced_dim, reduced_dim, n, 1.0, out.V.data(), reduced_dim,
                EV.data(), reduced_dim, 0.0, out.E.data(), reduced_dim);

    std::vector<Vec> GV(q, Vec(dim, 0.0));
    for (std::size_t c = 0; c < q; ++c) {
        const Vec& v = basis[c];
        Vec AtV(N), Av(nr);
        apply_At(v.data() + N, AtV.data());
        apply_A(v.data(), Av.data());
        for (std::size_t b = 0; b < N; ++b) GV[c][b] = in.R[b] * v[b] + AtV[b];
        for (std::size_t k = 0; k < nr; ++k) GV[c][N + k] = -Av[k];
    }
    out.G.assign(q * q, 0.0); out.B.assign(q * P, 0.0);
    for (std::size_t r = 0; r < q; ++r) {
        for (std::size_t c = 0; c < q; ++c) {
            out.G[r * q + c] = Dot(basis[r], GV[c]);
        }
        for (std::size_t p = 0; p < P; ++p) out.B[r * P + p] = Dot(basis[r], Bcol[p]);
    }
    for (std::size_t r = 0; r < q; ++r)
        for (std::size_t c = r + 1; c < q; ++c) {
            const double a = 0.5 * (out.E[r * q + c] + out.E[c * q + r]);
            out.E[r * q + c] = out.E[c * q + r] = a;
        }

    // Reduced magnetic energy must be >= 0 up to roundoff.
    std::vector<double> Ew(out.E), w(q);
    int iq = static_cast<int>(q), lwork = -1;
    char jobz = 'N';
    double wq = 0.0;
    RADIA_PRIMA_SYEV(&jobz, &uplo, &iq, Ew.data(), &iq, w.data(), &wq, &lwork, &info);
    lwork = std::max(1, static_cast<int>(wq));
    std::vector<double> work(lwork);
    RADIA_PRIMA_SYEV(&jobz, &uplo, &iq, Ew.data(), &iq, w.data(), work.data(), &lwork, &info);
    if (info != 0) throw std::runtime_error("peec_prima: dsyev info " + std::to_string(info));
    const double scale = std::max(std::fabs(w.front()), std::fabs(w.back()));
    const double tol = static_cast<double>(dim) * std::numeric_limits<double>::epsilon() * scale;
    if (w.front() < -tol)
        throw std::runtime_error("peec_prima: reduced inductance has negative energy (min eigenvalue "
                                 + std::to_string(w.front()) + " H, roundoff scale "
                                 + std::to_string(tol) + " H); is L positive semidefinite?");
    out.min_E_eig_over_max = scale > 0.0 ? w.front() / scale : 0.0;
    out.max_solve_residual = worst_residual;
    return out;
}

#endif  // HAVE_LAPACK


SurfaceModel ReduceSurface(const double* L, const double* M, const double* D,
                           const double* g, int n, int m, int order,
                           double s0, double z0, int threads) {
#ifndef HAVE_LAPACK
    throw std::runtime_error("BEM PRIMA requires LAPACK");
#else
    if (n <= 0 || m <= 0 || m > n || n > std::numeric_limits<int>::max() - m
        || order <= 0 || !(std::isfinite(s0) && s0 > 0)
        || !(std::isfinite(z0) && z0 > 0))
        throw std::invalid_argument("BEM PRIMA requires positive dimensions and real positive shift coefficients");
    const int dim = n + m;
    const auto n2 = static_cast<std::size_t>(n) * n;
    const auto nm = static_cast<std::size_t>(n) * m;
    auto finite = [](const double* data, std::size_t size) {
        return std::all_of(data, data + size, [](double x) { return std::isfinite(x); });
    };
    if (!finite(L, n2) || !finite(M, n2) || !finite(D, nm) || !finite(g, m))
        throw std::invalid_argument("BEM PRIMA matrices and drive must be finite");
    struct ThreadBudget {
        int previous;
        explicit ThreadBudget(int count) : previous(radia_blas_set_num_threads_local(count)) {}
        ~ThreadBudget() { radia_blas_set_num_threads_local(previous); }
    } budget(n >= 1024 ? threads : 1);

    using Clock = std::chrono::steady_clock;
    auto phase = Clock::now();
    auto seconds = [&] { return std::chrono::duration<double>(Clock::now() - phase).count(); };
    // Store the assembled operator in LAPACK column-major order. Quadrature
    // can make the Galerkin inductance matrix slightly asymmetric.
    Vec factor(static_cast<std::size_t>(dim) * dim, 0.0);
    double branch_scale = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const auto k = static_cast<std::size_t>(i) * n + j;
            const double value = s0 * L[k] + z0 * M[k];
            factor[static_cast<std::size_t>(j) * dim + i] = value;
            branch_scale = std::max(branch_scale, std::abs(value));
        }
    }
    double divergence_scale = 0.0;
    for (std::size_t k = 0; k < nm; ++k)
        divergence_scale = std::max(divergence_scale, std::abs(D[k]));
    if (!(branch_scale > 0 && divergence_scale > 0))
        throw std::invalid_argument("BEM PRIMA requires nonzero impedance and divergence");
    const double p_scale = branch_scale / divergence_scale;
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < n; ++j) {
            const double value = p_scale * D[static_cast<std::size_t>(i) * n + j];
            factor[static_cast<std::size_t>(i+n) * dim + j] = value;
            factor[static_cast<std::size_t>(j) * dim + i+n] = value;
        }
    std::vector<lapack_int> pivots(dim);
    if (LAPACKE_dgetrf(LAPACK_COL_MAJOR, dim, dim, factor.data(), dim, pivots.data()))
        throw std::runtime_error("BEM PRIMA shifted saddle factorization failed");

    const double factor_s = seconds();
    phase = Clock::now();
    auto multiply = [](const double* a, int rows, int cols, bool transpose,
                       const double* x, double* y, double alpha, double beta) {
        cblas_dgemv(CblasRowMajor, transpose ? CblasTrans : CblasNoTrans,
                    rows, cols, alpha, a, cols, x, 1, beta, y, 1);
    };
    SurfaceModel out;
    out.factor_s = factor_s;
    const double drive_square = cblas_ddot(m, g, 1, g, 1);
    Vec drive(dim, 0.0);
    for (int i = 0; i < m; ++i) drive[n+i] = p_scale*g[i];
    if (!(Norm(drive) > 0))
        throw std::invalid_argument("BEM PRIMA drive must be nonzero");
    Vec rhs = drive, previous(dim, 0.0), previous2(dim, 0.0);
    double previous_ratio = 0.0;
    std::vector<Vec> basis;
    auto shifted_solve = [&](const Vec& forcing) {
        Vec solution = forcing;
        if (LAPACKE_dgetrs(LAPACK_COL_MAJOR, 'N', dim, 1, factor.data(), dim,
                           pivots.data(), solution.data(), dim))
            throw std::runtime_error("BEM PRIMA shifted saddle solve failed");
        Vec residual = forcing;
        multiply(L, n, n, false, solution.data(), residual.data(), -s0, 1);
        multiply(M, n, n, false, solution.data(), residual.data(), -z0, 1);
        multiply(D, m, n, true, solution.data()+n, residual.data(), -p_scale, 1);
        for (int i = n; i < dim; ++i) residual[i] /= p_scale;
        multiply(D, m, n, false, solution.data(), residual.data()+n, -1, 1);
        const double rhs_norm = std::hypot(Norm(Vec(forcing.begin(), forcing.begin()+n)),
                                           Norm(Vec(forcing.begin()+n, forcing.end())) / p_scale);
        const double rel = Norm(residual) / std::max(rhs_norm, std::numeric_limits<double>::min());
        if (!(rel <= RELATIVE_LIMIT))
            throw std::runtime_error("BEM PRIMA shifted saddle solve true residual exceeds 1e-6");
        out.max_solve_residual = std::max(out.max_solve_residual, rel);
        return solution;
    };
    auto orthogonalize = [&](Vec& direction) {
        for (int pass = 0; pass < 2; ++pass)
            for (const auto& v : basis) {
                const double dot = Dot(direction, v);
                cblas_daxpy(n, -dot, v.data(), 1, direction.data(), 1);
            }
    };
    Vec constraint(m);
    auto constraint_error = [&](const Vec& direction) {
        multiply(D, m, n, false, direction.data(), constraint.data(), 1, 0);
        const double port = cblas_ddot(m, g, 1, constraint.data(), 1) / drive_square;
        cblas_daxpy(m, -port, g, 1, constraint.data(), 1);
        return Norm(constraint);
    };
    for (int k = 0; k < order; ++k) {
        if (k) {
            std::fill(rhs.begin(), rhs.end(), 0.0);
            multiply(L, n, n, false, previous.data(), rhs.data(), -2*s0, 0);
            multiply(M, n, n, false, previous.data(), rhs.data(), -z0, 1);
            multiply(L, n, n, false, previous2.data(), rhs.data(), -s0*previous_ratio, 1);
        }
        Vec moment = shifted_solve(rhs);
        const double scale = Norm(moment);
        if (!std::isfinite(scale))
            throw std::runtime_error("BEM PRIMA nonfinite moment");
        if (scale == 0)
            break;
        for (double& x : moment) x /= scale;
        previous_ratio = 1.0 / scale;
        previous2 = std::move(previous);
        previous = moment;
        // Identify the current subspace separately from the multiplier gauge.
        moment.resize(n);
        const double branch_norm = Norm(moment);
        orthogonalize(moment);
        double norm = Norm(moment);
        if (norm > 1e-10 * branch_norm) {
            // Reorthogonalization can expose small divergence errors in the
            // original shifted solves. Remove them with the same saddle
            // factors before normalizing the new current direction.
            if (constraint_error(moment) > RELATIVE_LIMIT * 0.01 * divergence_scale * norm) {
                Vec correction_rhs(dim, 0.0);
                for (int i = 0; i < m; ++i)
                    correction_rhs[n+i] = p_scale * constraint[i];
                const Vec correction = shifted_solve(correction_rhs);
                cblas_daxpy(n, -1.0, correction.data(), 1, moment.data(), 1);
                orthogonalize(moment);
                norm = Norm(moment);
            }
            if (norm <= 1e-10 * branch_norm)
                continue;
            for (double& x : moment) x /= norm;
            if (constraint_error(moment) > RELATIVE_LIMIT * 0.01 * divergence_scale)
                throw std::runtime_error("BEM PRIMA could not restore the current subspace constraint");
            basis.push_back(std::move(moment));
            out.basis_orders.push_back(k + 1);
            if (basis.size() == static_cast<std::size_t>(n)) break;
        }
    }
    out.moments_s = seconds();
    phase = Clock::now();
    out.q = static_cast<int>(basis.size());
    const int q = out.q;
    if (!q)
        throw std::runtime_error("BEM PRIMA constructed an empty basis");
    out.V.resize(static_cast<std::size_t>(n) * q);
    for (int j = 0; j < q; ++j)
        for (int i = 0; i < n; ++i)
            out.V[static_cast<std::size_t>(i)*q+j] = basis[j][i];
    Vec product(static_cast<std::size_t>(n)*q);
    auto project = [&](const double* a, Vec& reduced) {
        reduced.resize(static_cast<std::size_t>(q)*q);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, q, n, 1, a, n,
                    out.V.data(), q, 0, product.data(), q);
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, q, q, n, 1, out.V.data(),
                    q, product.data(), q, 0, reduced.data(), q);
    };
    project(L, out.L);
    project(M, out.M);
    Vec port(n);
    multiply(D, m, n, true, g, port.data(), 1.0/drive_square, 0);
    out.C.resize(q);
    multiply(out.V.data(), n, q, true, port.data(), out.C.data(), 1, 0);
    out.projection_s = seconds();
    return out;
#endif
}

}  // namespace peec_prima
}  // namespace radia
