#include "rad_beam_lie_map_pybind.h"

#include "rad_truncated_lie_map.h"

#include "rad_nanobind_array.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace nb = nanobind;
namespace lie = rad_lie::truncated;

namespace {

using F64Input = radia::ConstNumpyArray<double>;
using F64Output = radia::MutableNumpyArray<double>;

struct LieMap {
    int order;
    lie::Map map;
    lie::Factors factors;

    LieMap(int order_, lie::Map map_)
        : order(order_), map(std::move(map_)), factors(lie::Factorize(order, map)) {}
};

LieMap BuildMap(nb::object field_input, double length_m, double rigidity,
                int order, double reference_beta, double orbit_tolerance) {
    if (order < 1 || order > 6)
        throw std::invalid_argument("order must be 1..6");
    if (!std::isfinite(length_m) || length_m <= 0)
        throw std::invalid_argument("length_m must be positive and finite");
    if (!std::isfinite(rigidity) || rigidity == 0)
        throw std::invalid_argument("magnetic_rigidity_t_m must be nonzero and finite");
    const F64Input field = radia::ContiguousNumpyInput<double>(field_input);
    const std::size_t size = order + 1;
    if (field.ndim() != 4 || field.shape(0) < 3 || field.shape(0) % 2 == 0 ||
        field.shape(1) != 3 || field.shape(2) != size || field.shape(3) != size)
        throw std::invalid_argument(
            "field_taylor must have shape (2*steps+1, 3, order+1, order+1)");
    const double* data = field.data();
    if (!std::all_of(data, data + field.size(), [](double x) { return std::isfinite(x); }))
        throw std::invalid_argument("field_taylor must be finite");

    nb::gil_scoped_release release;
    const int steps = static_cast<int>((field.shape(0) - 1) / 2);
    std::vector<lie::Field> stations(field.shape(0));
    for (auto& station : stations) {
        for (auto* component : {&station.bx, &station.by, &station.bs})
            for (std::size_t i = 0; i < size; ++i)
                for (std::size_t j = 0; j < size; ++j)
                    (*component)[i][j] = *data++;
        station.curvature = station.by[0][0] / rigidity;
    }
    auto map = lie::Integrate(
        order, 0, length_m, steps,
        [&](double s) {
            const auto index = std::lround(s / length_m * 2 * steps);
            return lie::Hamiltonian(order, stations.at(index), 1 / rigidity,
                                    reference_beta);
        },
        orbit_tolerance);
    return {order, std::move(map)};
}

std::vector<lie::State> ReadStates(nb::object input) {
    const F64Input array = radia::ContiguousNumpyInput<double>(input);
    if (array.ndim() != 2 || array.shape(1) != 6)
        throw std::invalid_argument("states must have shape (n, 6)");
    std::vector<lie::State> states(array.shape(0));
    const double* source = array.data();
    for (auto& state : states)
        for (double& value : state) {
            value = *source++;
            if (!std::isfinite(value))
                throw std::invalid_argument("states must be finite");
        }
    return states;
}

F64Output StateArray(const std::vector<lie::State>& states) {
    auto output = radia::NumpyOutput<double>(
        {static_cast<std::ptrdiff_t>(states.size()), 6});
    double* target = output.data();
    for (const auto& state : states) target = std::copy(state.begin(), state.end(), target);
    return output;
}

}  // namespace

void ExportBeamLieMap(nb::module_& module) {
    nb::class_<LieMap>(module, "BeamLieMap", R"doc(
Transfer map of a static magnetic field about a design orbit, orders 1 to 6.

The map follows from the exact Hamiltonian on the curved design orbit,
without the paraxial approximation. States are rows
(x, px/p0, y, py/p0, zeta, delta). (x, y, s) is right-handed, y is normal to
the plane of the orbit, the length element along s is (1 + h x) ds, and
delta is the relative momentum deviation. The change of zeta is the arrival
delay against the reference particle times the speed of the particle; for
reference_beta = 1 it is the path length minus the length of the design orbit.
px and py are canonical in the gauge Ax = 0 with A = 0 on the design orbit:
py/p0 contains Ay / (B rho), Ay = integral of Bs from 0 to x.
Outside a longitudinal field they are the kinetic momenta.
)doc")
        .def(nb::new_(&BuildMap),
             nb::arg("field_taylor").none(), nb::arg("length_m"),
             nb::arg("magnetic_rigidity_t_m"), nb::arg("order") = 6,
             nb::arg("reference_beta") = 1.0,
             nb::arg("orbit_tolerance_per_m") = 1.0e-9, R"doc(
Integrate the map from Taylor coefficients of B on the design orbit.

field_taylor[k, c, i, j] is the coefficient of x^i y^j, in T/m^(i+j), of
component c = (Bx, By, Bs) at station k: the derivative divided by i! j!.
Only i + j <= order is used. The 2*steps+1 stations are equally spaced from
the entry to the exit; each of the steps uses its two ends and its middle.
Build one map per interval where the field is discontinuous along s.

The coefficients must belong to a static current-free field; this is not
checked. No derivative along s is needed. magnetic_rigidity_t_m carries the
sign of the charge, and the curvature of the design orbit is
h = By(0, 0) / magnetic_rigidity_t_m. ValueError is raised if a nonzero Bx on
the design orbit bends it out of its plane by more than orbit_tolerance_per_m.
)doc")
        .def_prop_ro("order", [](const LieMap& self) { return self.order; },
                     "Order of the map.")
        .def_prop_ro("exponents", [](const LieMap& self) {
            const auto& keys = lie::Keys(self.order);
            auto output = radia::NumpyOutput<int>(
                {static_cast<std::ptrdiff_t>(keys.size()), 5});
            int* target = output.data();
            for (const auto& key : keys) target = std::copy(key.begin(), key.end(), target);
            return output;
        }, "Exponents of (x, px/p0, y, py/p0, delta) of each monomial, shape (n, 5).")
        .def_prop_ro("coefficients", [](const LieMap& self) {
            auto output = radia::NumpyOutput<double>(
                {5, static_cast<std::ptrdiff_t>(self.map[0].size())});
            double* target = output.data();
            for (const auto& row : self.map) target = std::copy(row.begin(), row.end(), target);
            return output;
        }, "Coefficients of x, px/p0, y, py/p0 and the change of zeta, shape (5, n).")
        .def_prop_ro("matrix", [](const LieMap& self) {
            auto output = radia::NumpyOutput<double>({6, 6});
            double* matrix = output.data();
            std::fill(matrix, matrix + 36, 0.0);
            matrix[4 * 6 + 4] = matrix[5 * 6 + 5] = 1;
            const auto& keys = lie::Keys(1);
            for (std::size_t term = 1; term < keys.size(); ++term) {
                const int axis = static_cast<int>(
                    std::find(keys[term].begin(), keys[term].end(), 1) - keys[term].begin());
                for (int row = 0; row < 5; ++row)
                    matrix[row * 6 + (axis == 4 ? 5 : axis)] = self.map[row][term];
            }
            return output;
        }, "Linear part, shape (6, 6).")
        .def("__matmul__", [](const LieMap& self, const LieMap& first) {
            if (self.order != first.order)
                throw std::invalid_argument("maps must have the same order");
            nb::gil_scoped_release release;
            return LieMap(self.order, lie::Compose(self.order, self.map, first.map));
        }, nb::arg("first"),
        "Map of first followed by this map, truncated at their common order.")
        .def("Evaluate", [](const LieMap& self, nb::object input) {
            auto states = ReadStates(input);
            {
                nb::gil_scoped_release release;
                for (auto& state : states) state = lie::Evaluate(self.order, self.map, state);
            }
            return StateArray(states);
        }, nb::arg("states").none(),
        "Evaluate the truncated polynomials for states of shape (n, 6).")
        .def("Track", [](const LieMap& self, nb::object input, int midpoint_steps,
                         double tolerance, int maximum_iterations) {
            auto states = ReadStates(input);
            {
                nb::gil_scoped_release release;
                lie::Track(self.order, self.factors, states.data(), states.size(),
                           midpoint_steps, tolerance, maximum_iterations);
            }
            return StateArray(states);
        }, nb::arg("states").none(), nb::arg("midpoint_steps") = 8,
        nb::arg("tolerance") = 1.0e-14, nb::arg("maximum_iterations") = 30, R"doc(
Track states of shape (n, 6) through the factored Lie map.

The linear map and the flow of each generator are applied in turn. The
implicit midpoint rule takes midpoint_steps steps per generator and keeps each
step symplectic. Raises RuntimeError if an iteration does not converge.
)doc");
}
