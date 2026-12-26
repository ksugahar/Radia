#pragma once

#include "fgmres.hpp"

namespace radia::hddm::detail {

class DenseFactor {
public:
    DenseFactor(Vector matrix, int order, const Executor* executor = nullptr);
    std::size_t allocated_bytes() const {
        return (lower_.capacity() + inverse_diagonal_.capacity()) * sizeof(Complex);
    }
    void solve(Complex* rhs) const;
    void solve(Complex* rhs, int columns, int stride) const;

private:
    friend struct FaceElimination;
    DenseFactor() = default;
    Vector lower_;
    Vector inverse_diagonal_;
};

// All matrices are column major.
Vector face_weight(Vector local, const Vector& remote, int order);

struct FaceElimination {
    FaceElimination(const Vector& schur, int face, int primal);

    std::size_t allocated_bytes() const {
        return factor.allocated_bytes() + (extension.capacity() + coarse.capacity()) * sizeof(Complex);
    }
    void scale(Complex* rhs) const;

    DenseFactor factor;
    Vector extension; // D inverse times L inverse times S_FP.
    Vector coarse;    // S_PP minus (L inverse times S_FP) transposed times extension.
};

} // namespace radia::hddm::detail
