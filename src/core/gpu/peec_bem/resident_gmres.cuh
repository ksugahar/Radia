#pragma once

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <vector>

namespace radia_device_krylov {

using Scalar = std::complex<double>;
using DeviceScalar = cuDoubleComplex;

inline void check(cudaError_t code) {
    if (code != cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}

inline void check(cublasStatus_t code) {
    if (code != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS operation failed");
}

inline DeviceScalar convert(Scalar value) {
    return make_cuDoubleComplex(value.real(), value.imag());
}

class DeviceWorkspace {
public:
    explicit DeviceWorkspace(std::size_t count) { check(cudaMalloc(&data, count*sizeof(*data))); }
    ~DeviceWorkspace() { if (data) cudaFree(data); }
    DeviceWorkspace(const DeviceWorkspace&) = delete;
    DeviceWorkspace& operator=(const DeviceWorkspace&) = delete;
    DeviceScalar* data = nullptr;
};

struct Report {
    int iterations;
    double relative_residual;
    std::size_t scalar_readback_bytes;
    std::size_t scalar_parameter_bytes;
};

struct Rotation {
    double cosine;
    Scalar sine;

    static Rotation annihilate(Scalar a, Scalar b) {
        const double absa = std::abs(a);
        const double absb = std::abs(b);
        if (absb == 0.0) return {1.0, 0.0};
        const double norm = std::hypot(absa, absb);
        const Scalar phase = absa == 0.0 ? Scalar{1.0,0.0} : a/absa;
        return {absa/norm, phase*std::conj(b)/norm};
    }

    void apply(Scalar& a, Scalar& b) const {
        const Scalar x = cosine*a + sine*b;
        b = -std::conj(sine)*a + cosine*b;
        a = x;
    }
};

// Right-preconditioned complex GMRES. The operator and preconditioner
// enqueue device-vector work on the cuBLAS stream. Host control receives
// only Arnoldi scalar products and norms. No solve vector crosses.
template<class Apply, class Precondition>
Report gmres(cublasHandle_t handle, int n, DeviceScalar* x, const DeviceScalar* b,
             Apply apply, Precondition precondition, int restart, int max_iterations,
             double rtol) {
    if (n <= 0 || restart <= 0 || max_iterations <= 0 || !(rtol > 0.0))
        throw std::invalid_argument("invalid complex GMRES controls");
    cublasPointerMode_t mode;
    check(cublasGetPointerMode(handle, &mode));
    if (mode != CUBLAS_POINTER_MODE_HOST)
        throw std::invalid_argument("complex GMRES requires host scalar pointer mode");

    restart = std::min(restart, n);
    const int leading = restart + 1;
    DeviceWorkspace basis(std::size_t(n)*leading);
    DeviceWorkspace preconditioned(std::size_t(n)*restart);
    DeviceWorkspace work(n), residual(n);
    std::vector<Rotation> rotations(restart);
    std::vector<Scalar> h(std::size_t(leading)*restart), reduced_rhs(leading), coeff(restart);
    Report report{0, std::numeric_limits<double>::infinity(), 0, 0};
    const auto axpy = [&](Scalar alpha, const DeviceScalar* in, DeviceScalar* out) {
        const DeviceScalar parameter = convert(alpha);
        check(cublasZaxpy(handle, n, &parameter, in, 1, out, 1));
        report.scalar_parameter_bytes += sizeof(parameter);
    };
    const auto norm = [&](const DeviceScalar* value) {
        double result;
        check(cublasDznrm2(handle, n, value, 1, &result));
        report.scalar_readback_bytes += sizeof(result);
        if (!std::isfinite(result)) throw std::runtime_error("nonfinite GMRES norm");
        return result;
    };
    const auto copy = [&](const DeviceScalar* from, DeviceScalar* to) {
        check(cublasZcopy(handle, n, from, 1, to, 1));
    };
    const auto scale = [&](double value, DeviceScalar* data) {
        const DeviceScalar scalar = make_cuDoubleComplex(value, 0.0);
        check(cublasZscal(handle, n, &scalar, data, 1));
        report.scalar_parameter_bytes += sizeof(scalar);
    };
    const auto dot = [&](const DeviceScalar* a, const DeviceScalar* b_vector) {
        DeviceScalar coordinate;
        check(cublasZdotc(handle, n, a, 1, b_vector, 1, &coordinate));
        report.scalar_readback_bytes += sizeof(coordinate);
        return Scalar{cuCreal(coordinate), cuCimag(coordinate)};
    };
    const double rhs_norm = norm(b);
    const double denominator = std::max(rhs_norm, std::numeric_limits<double>::min());
    const auto true_residual = [&] {
        apply(x, work.data);
        copy(b, residual.data);
        axpy(-1.0, work.data, residual.data);
        const double absolute_residual = norm(residual.data);
        report.relative_residual = absolute_residual / denominator;
        return absolute_residual;
    };

    double current_norm = true_residual();
    while (report.relative_residual > rtol && report.iterations < max_iterations) {
        copy(residual.data, basis.data);
        scale(1.0/current_norm, basis.data);
        std::fill(reduced_rhs.begin(), reduced_rhs.end(), Scalar{});
        reduced_rhs[0] = current_norm;
        const int count = std::min(restart, max_iterations-report.iterations);
        int used = 0;
        for (int j = 0; j < count; ++j) {
            auto* const vj = basis.data + std::size_t(j)*n;
            auto* const zj = preconditioned.data + std::size_t(j)*n;
            precondition(vj, zj);
            apply(zj, work.data);
            Scalar* const column = h.data() + std::size_t(j)*leading;
            for (int i = 0; i <= j; ++i) {
                auto* const vi = basis.data + std::size_t(i)*n;
                column[i] = dot(vi, work.data);
                axpy(-column[i], vi, work.data);
            }
            const double following_norm = norm(work.data);
            column[j+1] = following_norm;
            for (int i = 0; i < j; ++i) rotations[i].apply(column[i], column[i+1]);
            rotations[j] = Rotation::annihilate(column[j], column[j+1]);
            rotations[j].apply(column[j], column[j+1]);
            rotations[j].apply(reduced_rhs[j], reduced_rhs[j+1]);
            ++used;
            ++report.iterations;
            if (std::abs(reduced_rhs[j+1])/denominator <= rtol || following_norm == 0.0) break;
            auto* const next = basis.data + std::size_t(j+1)*n;
            copy(work.data, next);
            scale(1.0/following_norm, next);
        }
        for (int i = used - 1; i >= 0; --i) {
            Scalar value = reduced_rhs[i];
            for (int j = i+1; j < used; ++j) value -= h[std::size_t(j)*leading+i]*coeff[j];
            const Scalar diagonal = h[std::size_t(i)*leading+i];
            if (std::abs(diagonal) == 0.0) throw std::runtime_error("singular GMRES projected operator");
            coeff[i] = value/diagonal;
        }
        for (int i = 0; i < used; ++i)
            axpy(coeff[i], preconditioned.data + std::size_t(i)*n, x);
        current_norm = true_residual();
    }
    if (!(report.relative_residual <= rtol))
        throw std::runtime_error("complex GMRES true residual exceeded tolerance");
    return report;
}

} // namespace radia_device_krylov
