#include "rad_truncated_lie_map.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace rad_lie::truncated {
namespace {

constexpr std::array<int, 5> stride{1, 8, 64, 512, 4096};
constexpr std::array<int, 5> conjugate{1, 0, 3, 2, 4};
constexpr std::array<double, 5> sign{1, -1, 1, -1, -1};
constexpr std::array<int, 5> state_index{0, 1, 2, 3, 5};

int Encode(const Key& key) {
    int code = 0;
    for (int i = 0; i < 5; ++i) code += stride[i] * key[i];
    return code;
}

struct Basis {
    std::array<std::vector<Key>, 8> keys;
    std::array<int, 32768> index{};
    std::vector<int> codes, degrees;

    void Append(Key key, int axis, int remaining, int degree) {
        if (axis == 4) {
            key[axis] = remaining;
            const int code = Encode(key);
            index[code] = static_cast<int>(codes.size());
            codes.push_back(code);
            degrees.push_back(degree);
            keys[degree].push_back(key);
            return;
        }
        for (int p = 0; p <= remaining; ++p) {
            key[axis] = p;
            Append(key, axis + 1, remaining - p, degree);
        }
    }

    Basis() {
        for (int degree = 0; degree <= 7; ++degree) {
            if (degree > 0) keys[degree] = keys[degree - 1];
            Append({}, 0, degree, degree);
        }
    }
};

const Basis& Monomials() {
    static const Basis basis;
    return basis;
}

void CheckOrder(int order) {
    if (order < 1 || order > 6) throw std::invalid_argument("map order must be 1..6");
}

template<class Scalar>
using Polynomial = std::vector<Scalar>;

template<class Scalar>
Polynomial<Scalar> Multiply(int order, const Polynomial<Scalar>& a,
                            const Polynomial<Scalar>& b) {
    const auto& basis = Monomials();
    Polynomial<Scalar> result(basis.keys[order].size());
    const auto na = std::min(a.size(), result.size());
    for (std::size_t i = 0; i < na; ++i) {
        if (a[i] == Scalar{}) continue;
        const auto nb = std::min(b.size(), basis.keys[order - basis.degrees[i]].size());
        for (std::size_t j = 0; j < nb; ++j) {
            if (b[j] != Scalar{}) result[basis.index[basis.codes[i] + basis.codes[j]]] += a[i] * b[j];
        }
    }
    return result;
}

template<class Scalar>
void Add(Polynomial<Scalar>& dest, const Polynomial<Scalar>& source, Scalar scale) {
    for (std::size_t i = 0; i < std::min(dest.size(), source.size()); ++i)
        dest[i] += scale * source[i];
}

template<class Scalar>
Polynomial<Scalar> Derivative(const Polynomial<Scalar>& source, int axis) {
    const auto& basis = Monomials();
    Polynomial<Scalar> result(source.size());
    for (std::size_t i = 0; i < source.size(); ++i) {
        const int power = basis.keys[7][i][axis];
        if (power) result[basis.index[basis.codes[i] - stride[axis]]] =
            Scalar(power) * source[i];
    }
    return result;
}

Coefficients Constant(int order, double value) {
    Coefficients result(Keys(order).size());
    result[0] = value;
    return result;
}

Coefficients Root(int degree, Coefficients input) {
    const double constant = input[0];
    input[0] = 0;
    for (double& coefficient : input) coefficient /= constant;
    auto term = Constant(degree, 1);
    auto result = term;
    double binomial = 1;
    for (int k = 1; k <= degree; ++k) {
        term = Multiply(degree, term, input);
        binomial *= (1.5 - k) / k;
        Add(result, term, binomial);
    }
    for (double& coefficient : result) coefficient *= std::sqrt(constant);
    return result;
}

void CheckMap(int order, const Map& map) {
    for (const auto& component : map) {
        if (component.size() != Keys(order).size() || component[0] != 0 ||
            !std::all_of(component.begin(), component.end(), [](double x) { return std::isfinite(x); }))
            throw std::invalid_argument("invalid fixed-origin map coefficients");
    }
}

Map Substitute(int order, const Map& outer, const Map& inner) {
    const auto& basis = Monomials();
    std::vector<Coefficients> monomials(Keys(order).size());
    monomials[0] = Constant(order, 1);
    auto delta = Constant(order, 0);
    delta[basis.index[stride[4]]] = 1;
    Map result;
    for (auto& component : result) component = Constant(order, 0);
    // Build only powers needed by the outer map, including their ancestors.
    std::vector<bool> needed(monomials.size());
    for (std::size_t i = monomials.size(); i-- > 1;) {
        for (const auto& component : outer) needed[i] = needed[i] || component[i] != 0;
        if (!needed[i]) continue;
        const auto& key = Keys(order)[i];
        const int axis = static_cast<int>(std::find_if(key.begin(), key.end(),
            [](int power) { return power != 0; }) - key.begin());
        needed[basis.index[basis.codes[i] - stride[axis]]] = true;
    }
    for (std::size_t i = 1; i < monomials.size(); ++i) {
        if (!needed[i]) continue;
        const auto& key = Keys(order)[i];
        const int axis = static_cast<int>(std::find_if(key.begin(), key.end(),
            [](int power) { return power != 0; }) - key.begin());
        monomials[i] = Multiply(order, monomials[basis.index[basis.codes[i] - stride[axis]]],
                               axis == 4 ? delta : inner[axis]);
        for (int row = 0; row < 5; ++row) {
            if (outer[row][i] != 0) Add(result[row], monomials[i], outer[row][i]);
        }
    }
    return result;
}

Map ComposeUnchecked(int order, const Map& outer, const Map& inner) {
    auto result = Substitute(order, outer, inner);
    Add(result[4], inner[4], 1.0);
    return result;
}

Map VectorField(int order, const Coefficients& h) {
    Map field;
    for (int row = 0; row < 5; ++row) {
        field[row] = Derivative(h, conjugate[row]);
        field[row].resize(Keys(order).size());
        field[row][0] = 0;
        for (double& c : field[row]) c *= sign[row];
    }
    return field;
}

void AddMap(Map& dest, const Map& source, double scale) {
    for (int row = 0; row < 5; ++row) Add(dest[row], source[row], scale);
}

Map LieFlow(int order, const Coefficients& h, int degree, double time) {
    const auto field = VectorField(order, h);
    auto flow = Identity(order);
    auto term = field;
    double weight = time;
    for (int k = 1; 1 + k * (degree - 2) <= order; ++k) {
        AddMap(flow, term, weight);
        if (1 + (k + 1) * (degree - 2) > order) break;
        for (auto& component : term) {
            auto bracket = Constant(order, 0);
            for (int axis = 0; axis < 4; ++axis)
                Add(bracket, Multiply(order, Derivative(component, axis), field[axis]), 1.0);
            component = std::move(bracket);
        }
        weight *= time / (k + 1);
    }
    return flow;
}

using Matrix = std::array<std::array<double, 5>, 5>;
using Vector = std::array<double, 5>;

Vector Solve(Matrix matrix, Vector rhs, int size) {
    for (int col = 0; col < size; ++col) {
        int pivot = col;
        for (int row = col + 1; row < size; ++row)
            if (std::abs(matrix[row][col]) > std::abs(matrix[pivot][col])) pivot = row;
        if (!(std::abs(matrix[pivot][col]) > 0))
            throw std::runtime_error("singular Lie map matrix");
        std::swap(matrix[col], matrix[pivot]);
        std::swap(rhs[col], rhs[pivot]);
        for (int row = col + 1; row < size; ++row) {
            const double scale = matrix[row][col] / matrix[col][col];
            for (int j = col + 1; j < size; ++j) matrix[row][j] -= scale * matrix[col][j];
            rhs[row] -= scale * rhs[col];
        }
    }
    for (int row = size; row-- > 0;) {
        for (int j = row + 1; j < size; ++j) rhs[row] -= matrix[row][j] * rhs[j];
        rhs[row] /= matrix[row][row];
    }
    return rhs;
}

double Value(const Coefficients& polynomial, const State& state) {
    std::array<std::array<double, 8>, 5> powers{};
    for (int axis = 0; axis < 5; ++axis) {
        powers[axis][0] = 1;
        for (int p = 1; p <= 7; ++p)
            powers[axis][p] = powers[axis][p - 1] * state[state_index[axis]];
    }
    double value = 0;
    for (std::size_t i = 0; i < polynomial.size(); ++i) {
        if (polynomial[i] == 0) continue;
        double term = polynomial[i];
        for (int axis = 0; axis < 5; ++axis)
            term *= powers[axis][Keys(7)[i][axis]];
        value += term;
    }
    return value;
}

void CheckFactors(int order, const Factors& factors) {
    CheckOrder(order);
    CheckMap(order, factors.linear);
    if (factors.generators.size() != static_cast<std::size_t>(order - 1))
        throw std::invalid_argument("wrong number of Lie generators");
    for (int degree = 3; degree <= order + 1; ++degree) {
        const auto& h = factors.generators[degree - 3];
        if (h.size() != Keys(degree).size() ||
            !std::all_of(h.begin(), h.end(), [](double x) { return std::isfinite(x); }) ||
            std::any_of(h.begin(), h.begin() + Keys(degree - 1).size(),
                        [](double x) { return x != 0; }))
            throw std::invalid_argument("invalid homogeneous Lie generator");
    }
}

} // namespace

const std::vector<Key>& Keys(int degree) {
    return Monomials().keys.at(degree);
}

Map Identity(int order) {
    CheckOrder(order);
    Map map;
    for (int axis = 0; axis < 5; ++axis) {
        map[axis] = Constant(order, 0);
        if (axis < 4) map[axis][Monomials().index[stride[axis]]] = 1;
    }
    return map;
}

Map Compose(int order, const Map& outer, const Map& inner) {
    CheckOrder(order);
    CheckMap(order, outer);
    CheckMap(order, inner);
    return ComposeUnchecked(order, outer, inner);
}

Coefficients Hamiltonian(int order, const Transverse& ay, const Transverse& as_cov,
                         double curvature, double normalization, double beta) {
    CheckOrder(order);
    if (ay[0][0] != 0 || as_cov[0][0] != 0 || !std::isfinite(curvature) ||
        !std::isfinite(normalization) || !(beta > 0 && beta <= 1))
        throw std::invalid_argument("invalid design-orbit gauge or Hamiltonian parameters");
    const auto& basis = Monomials();
    const int degree = order + 1;
    auto metric = Constant(degree, 1);
    auto momentum = Constant(degree, 1);
    auto px = Constant(degree, 0);
    auto mechanical_y = Constant(degree, 0);
    metric[basis.index[stride[0]]] = curvature;
    momentum[basis.index[stride[4]]] = 1;
    px[basis.index[stride[1]]] = 1;
    mechanical_y[basis.index[stride[3]]] = 1;
    auto longitudinal = Constant(degree, 0);
    for (int x = 0; x <= degree; ++x) {
        for (int y = 0; x + y <= degree; ++y) {
            const int index = basis.index[x * stride[0] + y * stride[2]];
            mechanical_y[index] -= normalization * ay[x][y];
            longitudinal[index] = normalization * as_cov[x][y];
        }
    }
    auto reference = Multiply(degree, momentum, momentum);
    auto radicand = reference;
    Add(radicand, Multiply(degree, px, px), -1.0);
    Add(radicand, Multiply(degree, mechanical_y, mechanical_y), -1.0);
    reference[0] += 1 / (beta * beta) - 1;
    auto result = Root(degree, reference);
    for (double& c : result) c /= beta;
    Add(result, Multiply(degree, metric, Root(degree, radicand)), -1.0);
    Add(result, longitudinal, -1.0);
    return result;
}

Coefficients Hamiltonian(int order, const Field& field, double normalization, double beta) {
    CheckOrder(order);
    Transverse ay{}, as_cov{};
    for (int x = 0; x <= order; ++x) {
        for (int y = 0; x + y <= order; ++y) {
            ay[x + 1][y] = field.bs[x][y] / (x + 1);
            const double metric_term = x == 0 ? 0 : field.curvature * field.by[x - 1][y];
            as_cov[x + 1][y] = -(field.by[x][y] + metric_term) / (x + 1);
        }
    }
    for (int y = 0; y <= order; ++y)
        as_cov[0][y + 1] = field.bx[0][y] / (y + 1);
    return Hamiltonian(order, ay, as_cov, field.curvature, normalization, beta);
}

Map Integrate(int order, double start, double length, int steps,
              const std::function<Coefficients(double)>& hamiltonian, double orbit_tolerance) {
    CheckOrder(order);
    if (!std::isfinite(start) || !std::isfinite(length) || !std::isfinite(start + length) ||
        steps < 1 || !(orbit_tolerance >= 0) || !std::isfinite(orbit_tolerance))
        throw std::invalid_argument("invalid integration interval, steps or orbit tolerance");
    auto field = [&](double s) {
        const auto h = hamiltonian(s);
        if (h.size() != Keys(order + 1).size() ||
            !std::all_of(h.begin(), h.end(), [](double x) { return std::isfinite(x); }))
            throw std::invalid_argument("invalid Hamiltonian coefficients");
        for (std::size_t i = 1; i < Keys(1).size(); ++i)
            if (std::abs(h[i]) > orbit_tolerance)
                throw std::invalid_argument("reference orbit is not a Hamiltonian fixed trajectory");
        return VectorField(order, h);
    };
    auto map = Identity(order);
    const double dt = length / steps;
    auto first = field(start);
    for (int i = 0; i < steps; ++i) {
        const auto mid = field(start + (i + 0.5) * dt);
        auto last = field(start + (i + 1) * dt);
        const auto k1 = Substitute(order, first, map);
        auto stage = map;
        AddMap(stage, k1, dt / 2);
        const auto k2 = Substitute(order, mid, stage);
        stage = map;
        AddMap(stage, k2, dt / 2);
        const auto k3 = Substitute(order, mid, stage);
        stage = map;
        AddMap(stage, k3, dt);
        const auto k4 = Substitute(order, last, stage);
        AddMap(map, k1, dt / 6);
        AddMap(map, k2, dt / 3);
        AddMap(map, k3, dt / 3);
        AddMap(map, k4, dt / 6);
        first = std::move(last);
    }
    return map;
}

State Evaluate(int order, const Map& map, const State& input) {
    CheckOrder(order);
    CheckMap(order, map);
    State output = input;
    for (int row = 0; row < 4; ++row) output[row] = Value(map[row], input);
    output[4] += Value(map[4], input);
    return output;
}

Factors Factorize(int order, const Map& map) {
    CheckOrder(order);
    CheckMap(order, map);
    Factors factors{map, {}};
    for (auto& row : factors.linear)
        std::fill(row.begin() + Keys(1).size(), row.end(), 0.0);
    Matrix linear{};
    const auto& basis = Monomials();
    for (int row = 0; row < 5; ++row)
        for (int col = 0; col < 5; ++col)
            linear[row][col] = row == 4 ? double(col == 4) :
                map[row][basis.index[stride[col]]];
    auto inverse = Identity(order);
    for (int col = 0; col < 5; ++col) {
        Vector unit{};
        unit[col] = 1;
        const auto solution = Solve(linear, unit, 5);
        for (int row = 0; row < 4; ++row)
            inverse[row][basis.index[stride[col]]] = solution[row];
    }
    inverse[4] = Substitute(order, factors.linear, inverse)[4];
    for (double& c : inverse[4]) c = -c;
    auto residual = ComposeUnchecked(order, map, inverse);
    for (int degree = 3; degree <= order + 1; ++degree) {
        auto h = Constant(degree, 0);
        for (int row = 0; row < 5; ++row) {
            for (std::size_t i = Keys(degree - 2).size(); i < Keys(degree - 1).size(); ++i)
                h[basis.index[basis.codes[i] + stride[conjugate[row]]]] +=
                    residual[row][i] * sign[row] / degree;
        }
        if (degree <= order)
            residual = ComposeUnchecked(order, LieFlow(order, h, degree, -1), residual);
        factors.generators.push_back(std::move(h));
    }
    return factors;
}

Map Reconstruct(int order, const Factors& factors) {
    CheckFactors(order, factors);
    auto map = factors.linear;
    for (int degree = order + 1; degree >= 3; --degree)
        map = ComposeUnchecked(order, LieFlow(order, factors.generators[degree - 3], degree, 1), map);
    return map;
}

void Track(int order, const Factors& factors, State* states, std::size_t count,
           int midpoint_steps, double tolerance, int maximum_iterations) {
    CheckFactors(order, factors);
    if (midpoint_steps < 1 || !(tolerance > 0) || !std::isfinite(tolerance) ||
        maximum_iterations < 1 || (!states && count))
        throw std::invalid_argument("invalid midpoint tracking options");
    for (std::size_t i = 0; i < count; ++i) states[i] = Evaluate(order, factors.linear, states[i]);
    const double dt = 1.0 / midpoint_steps;
    for (int degree = order + 1; degree >= 3; --degree) {
        const auto field = VectorField(order, factors.generators[degree - 3]);
        std::array<std::array<Coefficients, 4>, 4> jacobian;
        for (int row = 0; row < 4; ++row)
            for (int col = 0; col < 4; ++col)
                jacobian[row][col] = Derivative(field[row], col);
        for (std::size_t i = 0; i < count; ++i) {
            for (int step = 0; step < midpoint_steps; ++step) {
                State& state = states[i];
                State midpoint = state;
                for (int iteration = 0;; ++iteration) {
                    Vector residual{};
                    double defect = 0;
                    for (int row = 0; row < 4; ++row) {
                        residual[row] = state[row] + dt / 2 * Value(field[row], midpoint) - midpoint[row];
                        if (!std::isfinite(residual[row]))
                            throw std::runtime_error("nonfinite Lie midpoint residual");
                        defect = std::max(defect, std::abs(residual[row]));
                    }
                    if (defect <= tolerance) break;
                    if (iteration == maximum_iterations)
                        throw std::runtime_error("Lie midpoint iteration did not converge");
                    Matrix matrix{};
                    for (int row = 0; row < 4; ++row)
                        for (int col = 0; col < 4; ++col)
                            matrix[row][col] = double(row == col) -
                                dt / 2 * Value(jacobian[row][col], midpoint);
                    const auto correction = Solve(matrix, residual, 4);
                    for (int row = 0; row < 4; ++row) midpoint[row] += correction[row];
                }
                for (int row = 0; row < 4; ++row) state[row] = 2 * midpoint[row] - state[row];
                state[4] += dt * Value(field[4], midpoint);
            }
        }
    }
}

} // namespace rad_lie::truncated
