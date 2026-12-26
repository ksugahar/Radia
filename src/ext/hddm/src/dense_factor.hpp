#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {

inline Complex multiply_components(Complex a, Complex b)
{
    return {a.real() * b.real() - a.imag() * b.imag(),
            a.real() * b.imag() + a.imag() * b.real()};
}


// The first width columns of a column-major symmetric matrix are eliminated.
// The trailing lower triangle is updated in place.
void dense_ldlt(int order, int width, Complex* matrix, int stride,
                Complex* inverse_diagonal, const Executor* executor = nullptr);
std::size_t packed_lower_size(int order);
void pack_lower(int order, const Complex* matrix, int stride, Complex* packed);
void solve_lower(int order, const Complex* packed, Complex* rhs);
void solve_lower_transpose(int order, const Complex* packed, Complex* rhs);
void solve_lower(int order, const Complex* packed, Complex* rhs, int columns, int stride);
void solve_lower_transpose(int order, const Complex* packed, Complex* rhs, int columns, int stride);

} // namespace radia::hddm::detail
