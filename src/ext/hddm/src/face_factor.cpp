#include "face_factor.hpp"

#include "dense_factor.hpp"

#include <algorithm>
#include <utility>

#include "mkl_triangle.hpp"

namespace radia::hddm::detail {
namespace {

Vector face_block(const Vector& schur, int face, int order)
{
    Vector block(std::size_t(face) * face);
    for (int j = 0; j < face; ++j) {
        for (int i = j; i < face; ++i) {
            block[std::size_t(j) * face + i] = schur[std::size_t(j) * order + i];
        }
    }
    return block;
}

} // namespace

DenseFactor::DenseFactor(Vector matrix, int order, const Executor* executor)
    : lower_(packed_lower_size(order)), inverse_diagonal_(order)
{
    dense_ldlt(order, order, matrix.data(), order, inverse_diagonal_.data(), executor);
    pack_lower(order, matrix.data(), order, lower_.data());
}

void DenseFactor::solve(Complex* rhs) const
{
    const int order = static_cast<int>(inverse_diagonal_.size());
    solve_lower(order, lower_.data(), rhs);
    for (int i = 0; i < order; ++i) {
        rhs[i] *= inverse_diagonal_[i];
    }
    solve_lower_transpose(order, lower_.data(), rhs);
}

void DenseFactor::solve(Complex* rhs, int columns, int stride) const
{
    const int order = static_cast<int>(inverse_diagonal_.size());
    if (order == 0 || columns == 0) {
        return;
    }
    solve_lower(order, lower_.data(), rhs, columns, stride);
    for (int j = 0; j < columns; ++j) {
        for (int i = 0; i < order; ++i) {
            rhs[std::size_t(j) * stride + i] *= inverse_diagonal_[i];
        }
    }
    solve_lower_transpose(order, lower_.data(), rhs, columns, stride);
}

Vector face_weight(Vector local, const Vector& remote, int order)
{
    Vector sum(local.size());
    for (std::size_t i = 0; i < sum.size(); ++i) {
        sum[i] = local[i] + remote[i];
    }
    const DenseFactor factor(std::move(sum), order);
    factor.solve(local.data(), order, order);
    return local;
}

FaceElimination::FaceElimination(const Vector& schur, int face, int primal)
    : extension(std::size_t(face) * primal),
      coarse(std::size_t(primal) * primal)
{
    const int order = face + primal;
    auto lower = face_block(schur, face, order);
    factor.inverse_diagonal_.resize(face);
    dense_ldlt(face, face, lower.data(), face, factor.inverse_diagonal_.data());
    for (int j = 0; j < primal; ++j) {
        if (face != 0) {
            std::copy_n(schur.data() + std::size_t(face + j) * order, face,
                        extension.data() + std::size_t(j) * face);
        }
        std::copy_n(schur.data() + std::size_t(face + j) * order + face + j, primal - j,
                    coarse.data() + std::size_t(j) * primal + j);
    }
    if (face != 0 && primal != 0) {
        const Complex one{1}, minus_one{-1};
        cblas_ztrsm(CblasColMajor, CblasLeft, CblasLower, CblasNoTrans, CblasUnit,
                    face, primal, &one, lower.data(), face, extension.data(), face);
        const auto forward_block = extension;
        for (int j = 0; j < primal; ++j) {
            scale(extension.data() + std::size_t(j) * face);
        }
        hddm_zgemmt(CblasColMajor, CblasLower, CblasTrans, CblasNoTrans, primal, face,
                    &minus_one, forward_block.data(), face,
                    extension.data(), face, &one, coarse.data(), primal);
        cblas_ztrsm(CblasColMajor, CblasLeft, CblasLower, CblasTrans, CblasUnit,
                    face, primal, &one, lower.data(), face, extension.data(), face);
    }
    factor.lower_.resize(packed_lower_size(face));
    pack_lower(face, lower.data(), face, factor.lower_.data());
    for (int j = 0; j < primal; ++j) {
        for (int i = j + 1; i < primal; ++i) {
            coarse[std::size_t(i) * primal + j] = coarse[std::size_t(j) * primal + i];
        }
    }
}

void FaceElimination::scale(Complex* rhs) const
{
    for (std::size_t i = 0; i < factor.inverse_diagonal_.size(); ++i) {
        rhs[i] = multiply_components(rhs[i], factor.inverse_diagonal_[i]);
    }
}

} // namespace radia::hddm::detail
