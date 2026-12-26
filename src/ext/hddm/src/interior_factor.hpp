#pragma once

#include "hddm/solver.hpp"

#include <cstdint>
#include <utility>

namespace radia::hddm::detail {

using SparseEntry = std::pair<int, Complex>;

struct SparseColumns {
    std::vector<std::size_t> offsets;
    std::vector<SparseEntry> entries;

    std::size_t size() const { return offsets.size() - 1; }
    struct Column {
        std::vector<SparseEntry>::const_iterator first, last;
        auto begin() const { return first; }
        auto end() const { return last; }
    };
    Column operator[](std::size_t column) const {
        return {entries.begin() + offsets[column], entries.begin() + offsets[column + 1]};
    }
};

// Eliminate the interior columns and leave the trailing Schur complement.
// Input columns are lower triangular in interior elimination order.
class InteriorFactor {
public:
    InteriorFactor(const SparseColumns& columns, int interior,
                   std::vector<Complex>& schur, std::vector<Complex>& panel);
    std::size_t stored_entries() const { return values_.size() + inverse_diagonal_.size() +
               real_values_.size() + real_inverse_diagonal_.size(); }
    std::size_t real_entries() const { return real_values_.size() + real_inverse_diagonal_.size(); }
    std::size_t allocated_bytes() const {
        return panels_.capacity() * sizeof(Panel) + rows_.capacity() * sizeof(std::int32_t)
             + (real_values_.capacity() + real_inverse_diagonal_.capacity()) * sizeof(double)
             + (values_.capacity() + inverse_diagonal_.capacity()) * sizeof(Complex);
    }
    void solve(Complex* rhs) const;

private:
    template<class Scalar>
    void build(const SparseColumns& columns, int interior, std::vector<Scalar>& schur,
               std::vector<Scalar>& panel, std::vector<Scalar>& values,
               std::vector<Scalar>& inverse_diagonal);
    template<class Scalar>
    void solve_columns(Scalar* rhs, const std::vector<Scalar>& values,
                       const std::vector<Scalar>& inverse_diagonal) const;

    struct Panel {
        int first, width, rows;
        std::size_t row_offset, value_offset;
    };
    std::vector<Panel> panels_;
    std::vector<std::int32_t> rows_;
    std::vector<double> real_values_, real_inverse_diagonal_;
    std::vector<Complex> values_;
    std::vector<Complex> inverse_diagonal_;
};

} // namespace radia::hddm::detail
