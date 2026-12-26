#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace rad_lie::truncated {

// Exponents are ordered by total degree, then lexicographically in
// (x, px, y, py, delta). The fifth output is the increment of zeta.
using Key = std::array<int, 5>;
using State = std::array<double, 6>; // x, px, y, py, zeta, delta
using Coefficients = std::vector<double>;
using Map = std::array<Coefficients, 5>;
using Transverse = std::array<std::array<double, 8>, 8>;

struct Field {
    Transverse bx{}, by{}, bs{}; // Taylor coefficients, including 1/(i! j!)
    double curvature = 0;
};

const std::vector<Key>& Keys(int degree);
Map Identity(int order);
Map Compose(int order, const Map& outer, const Map& inner);
Coefficients Hamiltonian(int order, const Transverse& ay, const Transverse& as_cov,
                         double curvature, double normalization, double beta);
Coefficients Hamiltonian(int order, const Field& field, double normalization, double beta);

// The callback returns the Hamiltonian at the requested longitudinal position.
// Each interval between discontinuities should be integrated separately.
Map Integrate(int order, double start, double length, int steps,
              const std::function<Coefficients(double)>& hamiltonian,
              double orbit_tolerance);
State Evaluate(int order, const Map& map, const State& input);

struct Factors {
    Map linear;
    std::vector<Coefficients> generators; // f3, f4, ..., in increasing degree
};

Factors Factorize(int order, const Map& map);
Map Reconstruct(int order, const Factors& factors);
void Track(int order, const Factors& factors, State* states, std::size_t count,
           int midpoint_steps, double tolerance, int maximum_iterations);

} // namespace rad_lie::truncated
