#include "gauge.hpp"

#include <mkl.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace radia::hddm::detail {
namespace {

using Matrix = std::vector<double>;

Matrix solve(Matrix matrix, Matrix rhs, int n, int columns)
{
    std::vector<MKL_INT> pivots(n);
    if (LAPACKE_dgesv(LAPACK_COL_MAJOR, n, columns, matrix.data(), n, pivots.data(),
                     rhs.data(), n) != 0) {
        throw std::runtime_error("singular gauge face system");
    }
    return rhs;
}

void symmetrize(Matrix& matrix, int n)
{
    for (int j = 0; j < n; ++j) {
        for (int i = j + 1; i < n; ++i) {
            const auto a = std::size_t(j) * n + i;
            const auto b = std::size_t(i) * n + j;
            matrix[a] = matrix[b] = (matrix[a] + matrix[b]) * 0.5;
        }
    }
}

Matrix parallel_sum(const Matrix& a, const Matrix& b, int n)
{
    Matrix sum(a.size()), result(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum[i] = a[i] + b[i];
    }
    const auto x = solve(std::move(sum), b, n, n);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, n, n,
                1, a.data(), n, x.data(), n, 0, result.data(), n);
    symmetrize(result, n);
    return result;
}

} // namespace

std::vector<GaugeFace> gauge_faces(const Subdomain& sub)
{
    const int dual = sub.face_size;
    Matrix block(std::size_t(dual) * dual);
    for (int j = 0; j < dual; ++j) {
        for (int i = 0; i < dual; ++i) {
            const auto value = sub.schur[std::size_t(j) * sub.boundary.size() + i];
            block[std::size_t(j) * dual + i] = value.real() + value.imag();
        }
    }
    Matrix inverse;
    if (sub.faces.size() > 1) {
        inverse = block;
        std::vector<MKL_INT> pivots(dual);
        if (LAPACKE_dgetrf(LAPACK_COL_MAJOR, dual, dual, inverse.data(), dual,
                         pivots.data()) != 0 ||
            LAPACKE_dgetri(LAPACK_COL_MAJOR, dual, inverse.data(), dual,
                         pivots.data()) != 0) {
            throw std::runtime_error("singular gauge dual system");
        }
    }
    std::vector<GaugeFace> results;
    for (const auto& face : sub.faces) {
        const int n = face.size;
        GaugeFace result;
        result.fixed.resize(std::size_t(n) * n);
        for (int j = 0; j < n; ++j) {
            const auto offset = std::size_t(face.begin + j) * dual + face.begin;
            std::copy_n(block.data() + offset, n, result.fixed.data() + std::size_t(j) * n);
        }
        result.relaxed = result.fixed;
        if (!inverse.empty()) {
            // The inverse of this principal inverse block is the face Schur complement.
            Matrix principal(std::size_t(n) * n), identity(principal.size());
            for (int j = 0; j < n; ++j) {
                const auto offset = std::size_t(face.begin + j) * dual + face.begin;
                std::copy_n(inverse.data() + offset, n, principal.data() + std::size_t(j) * n);
                identity[std::size_t(j) * n + j] = 1;
            }
            result.relaxed = solve(std::move(principal), std::move(identity), n, n);
            symmetrize(result.relaxed, n);
        }
        results.push_back(std::move(result));
    }
    return results;
}

std::vector<std::vector<double>> gauge_components(const GaugeFace& first,
                                                  const GaugeFace& second, int n,
                                                  bool screen, int* inertia, GaugeFloor* statistics)
{
    auto fixed = parallel_sum(first.fixed, second.fixed, n);
    auto relaxed = parallel_sum(first.relaxed, second.relaxed, n);
    Matrix scale(n), eigenvalues(n);
    for (int i = 0; i < n; ++i) {
        const auto diagonal = std::size_t(i) * n + i;
        const double value = first.fixed[diagonal] + second.fixed[diagonal];
        if (!(value > 0) || !std::isfinite(value)) {
            throw std::runtime_error("invalid gauge face scale");
        }
        scale[i] = 1 / std::sqrt(value);
    }
    double norm = 0;
    for (int j = 0; j < n; ++j) {
        double sum = 0;
        for (int i = 0; i < n; ++i) {
            const auto index = std::size_t(j) * n + i;
            fixed[index] *= scale[i] * scale[j];
            relaxed[index] *= scale[i] * scale[j];
            sum += std::abs(relaxed[index]);
        }
        norm = std::max(norm, sum);
    }
    if (!(norm > 0) || !std::isfinite(norm)) {
        throw std::runtime_error("invalid relaxed gauge face norm");
    }
    const double minimum_floor = 1e-13 * norm;
    auto trial = relaxed;
    for (int i = 0; i < n; ++i) {
        trial[std::size_t(i) * n + i] -= minimum_floor;
    }
    const bool needs_floor = LAPACKE_dpotrf(LAPACK_COL_MAJOR, 'L', n, trial.data(), n) != 0;
    if (statistics && !needs_floor) {
        trial = relaxed;
        Matrix spectrum(n);
        if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'N', 'L', n, trial.data(), n, spectrum.data()) != 0) {
            throw std::runtime_error("relaxed gauge face eigensolve failed");
        }
        *statistics = {spectrum.front(), minimum_floor, 0};
    }
    if (needs_floor) {
        trial = relaxed;
        Matrix spectrum(n);
        if (LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', n,
                         trial.data(), n, spectrum.data()) != 0) {
            throw std::runtime_error("relaxed gauge face eigensolve failed");
        }
        if (spectrum.front() < -1e-10 * norm) {
            throw std::runtime_error("relaxed gauge face is materially indefinite");
        }
        const double floor = std::max(minimum_floor, -2 * spectrum.front());
        if (statistics) {
            *statistics = {spectrum.front(), floor, 0};
        }
        for (int j = 0; j < n && spectrum[j] < floor; ++j) {
            if (statistics) {
                ++statistics->raised;
            }
            cblas_dsyr(CblasColMajor, CblasLower, n, floor - spectrum[j],
                       trial.data() + std::size_t(j) * n, 1, relaxed.data(), n);
        }
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < j; ++i) {
                relaxed[std::size_t(j) * n + i] = relaxed[std::size_t(i) * n + j];
            }
        }
    }
    constexpr double cutoff = 100;
    if (screen) {
        Matrix shifted(fixed.size());
        for (std::size_t i = 0; i < shifted.size(); ++i) {
            shifted[i] = fixed[i] - cutoff * relaxed[i];
        }
        std::vector<MKL_INT> pivots(n);
        const auto info = LAPACKE_dsytrf(LAPACK_COL_MAJOR, 'L', n, shifted.data(),
                                         n, pivots.data());
        if (info < 0) {
            throw std::runtime_error("gauge inertia factorization failed");
        }
        int positive = 0;
        for (int i = 0; info == 0 && i < n; ++i) {
            const double a = shifted[std::size_t(i) * n + i];
            if (pivots[i] > 0) {
                positive += a > 0;
            } else {
                const double b = shifted[std::size_t(i) * n + i + 1];
                const double c = shifted[std::size_t(i + 1) * (n + 1)];
                const double half_trace = (a + c) * 0.5;
                const double radius = std::hypot((a - c) * 0.5, b);
                positive += (half_trace + radius > 0) + (half_trace - radius > 0);
                ++i;
            }
        }
        if (inertia) {
            *inertia = info == 0 ? positive : -1;
        }
        if (info == 0 && positive == 0) {
            return {};
        }
    }
    auto eigenvectors = fixed;
    if (LAPACKE_dsygv(LAPACK_COL_MAJOR, 1, 'V', 'L', n, eigenvectors.data(), n,
                     relaxed.data(), n, eigenvalues.data()) != 0) {
        throw std::runtime_error("gauge face eigensolve failed");
    }
    std::vector<Matrix> components;
    for (int j = 0; j < n; ++j) {
        if (eigenvalues[j] > cutoff) {
            Matrix weights(n);
            cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, 1, fixed.data(), n,
                        eigenvectors.data() + std::size_t(j) * n, 1, 0, weights.data(), 1);
            double magnitude = 0;
            for (int i = 0; i < n; ++i) {
                weights[i] /= scale[i];
                magnitude = std::max(magnitude, std::abs(weights[i]));
            }
            for (auto& value : weights) {
                value /= magnitude;
            }
            components.push_back(std::move(weights));
        }
    }
    return components;
}

GaugeBasis gauge_basis(const std::vector<std::vector<double>>& components, int n)
{
    const auto count = static_cast<int>(components.size());
    if (n < 0 || count > n) {
        throw std::invalid_argument("invalid gauge basis dimensions");
    }
    GaugeBasis result;
    result.transform.resize(std::size_t(n) * n);
    for (int i = 0; i < n; ++i) {
        result.transform[std::size_t(i) * n + i] = 1;
    }
    if (count == 0) {
        return result;
    }
    // Rank-revealing QR on the constraint rows chooses distinct face coordinates.
    Matrix weights(std::size_t(n) * count);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < count; ++i) {
            if (components[i].size() != static_cast<std::size_t>(n)) {
                throw std::invalid_argument("invalid gauge component width");
            }
            weights[std::size_t(j) * count + i] = components[i][j];
        }
    }
    auto qr = weights;
    Matrix tau(count);
    std::vector<MKL_INT> permutation(n);
    if (LAPACKE_dgeqp3(LAPACK_COL_MAJOR, count, n, qr.data(), count,
                      permutation.data(), tau.data()) != 0) {
        throw std::runtime_error("gauge constraint pivot selection failed");
    }
    Matrix pivot_matrix(std::size_t(count) * count);
    std::vector<bool> is_pivot(n);
    for (int j = 0; j < count; ++j) {
        const int pivot = permutation[j] - 1;
        if (std::abs(qr[std::size_t(j) * count + j]) <=
            1e-12 * std::abs(qr.front())) {
            throw std::runtime_error("dependent gauge components");
        }
        result.pivots.push_back(pivot);
        is_pivot[pivot] = true;
        auto* column = pivot_matrix.data() + std::size_t(j) * count;
        std::copy_n(weights.data() + std::size_t(pivot) * count, count, column);
    }
    for (int j = 0; j < n; ++j) {
        auto* rhs = weights.data() + std::size_t(j) * count;
        if (is_pivot[j]) {
            std::fill_n(rhs, count, 0);
        } else {
            for (int i = 0; i < count; ++i) {
                rhs[i] = -rhs[i];
            }
        }
    }
    for (int i = 0; i < count; ++i) {
        weights[std::size_t(result.pivots[i]) * count + i] =
            *std::max_element(components[i].begin(), components[i].end(),
                [](double a, double b) { return std::abs(a) < std::abs(b); });
    }
    const auto coefficients = solve(std::move(pivot_matrix), std::move(weights), count, n);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < count; ++i) {
            result.transform[std::size_t(j) * n + result.pivots[i]] =
                coefficients[std::size_t(j) * count + i];
        }
    }
    return result;
}

} // namespace radia::hddm::detail
