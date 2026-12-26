// Independent checks for the static Hamiltonian map and a one-thread benchmark.
#include "rad_truncated_lie_map.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace lie = rad_lie::truncated;
using lie::State;
using lie::Map;

constexpr double length = 0.125;
constexpr double orbit_tolerance = 1e-14;

int Degree(const lie::Key& key) {
    int result = 0;
    for (int p : key) result += p;
    return result;
}

std::size_t Index(int order, const lie::Key& key) {
    const auto& keys = lie::Keys(order);
    return static_cast<std::size_t>(std::find(keys.begin(), keys.end(), key) - keys.begin());
}

// Re[(x+iy)^(n+1)]/(n+1) gives covariant -As for a straight
// normal multipole with midplane By = x^n.
lie::Field Multipoles(int highest) {
    lie::Field field;
    for (int n = 1; n <= highest; ++n) {
        int binomial = 1;
        for (int y = 0; y <= n; ++y) {
            if (y % 2 == 0) field.by[n-y][y] = (y % 4 == 0 ? 1 : -1) * binomial;
            if (y == n && y % 2 != 0) field.bx[0][y] = y % 4 == 1 ? 1 : -1;
            binomial = binomial * (n-y) / (y+1);
        }
    }
    return field;
}

State Direct(State state, int highest, int steps) {
    // Independent analytic RHS on the invariant midplane at beta=1.
    auto rhs = [highest](const State& z) -> State {
        const double momentum = 1 + z[5];
        const double longitudinal = std::sqrt(momentum * momentum - z[1] * z[1]);
        double by = 0;
        for (int degree = highest; degree >= 1; --degree) by = (by + 1) * z[0];
        return {z[1] / longitudinal, -by, 0, 0, momentum / longitudinal - 1, 0};
    };
    auto advance = [](State z, const State& increment, double dt) {
        for (int i = 0; i < 6; ++i) z[i] += dt * increment[i];
        return z;
    };
    const double dt = length / steps;
    for (int i = 0; i < steps; ++i) {
        const auto a = rhs(state);
        const auto b = rhs(advance(state, a, dt / 2));
        const auto c = rhs(advance(state, b, dt / 2));
        const auto d = rhs(advance(state, c, dt));
        for (int j = 0; j < 6; ++j) state[j] += dt / 6 * (a[j] + 2*b[j] + 2*c[j] + d[j]);
    }
    return state;
}

double Error(const State& left, const State& right) {
    double result = 0;
    for (int i = 0; i < 6; ++i) result = std::max(result, std::abs(left[i] - right[i]));
    return result;
}

Map Build(int order, const lie::Field& field, int steps) {
    const auto h = lie::Hamiltonian(order, field, 1, 1);
    return lie::Integrate(order, 0, length, steps, [&](double) { return h; }, orbit_tolerance);
}

constexpr std::array<int, 6> partner{1, 0, 3, 2, 5, 4};
constexpr std::array<int, 6> axis{0, 1, 2, 3, -1, 4};
constexpr std::array<int, 6> signs{1, -1, 1, -1, -1, 1};

double PoissonDefect(const Map& map) {
    using Sparse = std::map<lie::Key, double>;
    std::array<Sparse, 6> outputs;
    const lie::Key zero{};
    auto delta = zero;
    delta[4] = 1;
    outputs[5][delta] = 1;
    for (int row = 0; row < 5; ++row)
        for (std::size_t i = 0; i < map[row].size(); ++i)
            if (map[row][i] != 0) outputs[row][lie::Keys(6)[i]] = map[row][i];
    std::array<std::array<Sparse, 6>, 6> derivative;
    derivative[4][4][zero] = 1;
    for (int row = 0; row < 6; ++row) {
        for (int col = 0; col < 6; ++col) {
            if (axis[col] < 0) continue;
            for (const auto& [key, c] : outputs[row]) {
                auto power = key;
                if (power[axis[col]] > 0) {
                    --power[axis[col]];
                    derivative[row][col][power] = c * key[axis[col]];
                }
            }
        }
    }
    double defect = 0;
    for (int row = 0; row < 6; ++row) {
        for (int col = row + 1; col < 6; ++col) {
            Sparse bracket;
            if (partner[row] == col) bracket[zero] = -signs[row];
            for (int input = 0; input < 6; ++input) {
                for (const auto& [a, x] : derivative[row][input]) {
                    for (const auto& [b, y] : derivative[col][partner[input]]) {
                        if (Degree(a) + Degree(b) > 5) continue;
                        auto power = a;
                        for (int k = 0; k < 5; ++k) power[k] += b[k];
                        bracket[power] += signs[input] * x * y;
                    }
                }
            }
            for (const auto& entry : bracket) defect = std::max(defect, std::abs(entry.second));
        }
    }
    return defect;
}

void FiniteDefect(const lie::Factors& factors, State probe) {
    std::array<std::array<double, 6>, 6> jacobian{};
    constexpr double epsilon = 1e-5;
    for (int col = 0; col < 6; ++col) {
        State a = probe, b = probe;
        a[col] += epsilon;
        b[col] -= epsilon;
        lie::Track(6, factors, &a, 1, 16, 1e-15, 12);
        lie::Track(6, factors, &b, 1, 16, 1e-15, 12);
        for (int row = 0; row < 6; ++row) jacobian[row][col] = (a[row] - b[row]) / (2 * epsilon);
    }
    double defect = 0;
    for (int row = 0; row < 6; ++row)
        for (int col = 0; col < 6; ++col) {
            double residual = partner[row] == col ? -signs[row] : 0;
            for (int k = 0; k < 6; ++k)
                residual += jacobian[k][row] * signs[k] * jacobian[partner[k]][col];
            defect = std::max(defect, std::abs(residual));
        }
    double determinant = 1;
    for (int k = 0; k < 6; ++k) {
        determinant *= jacobian[k][k];
        for (int row = k+1; row < 6; ++row) {
            const double ratio = jacobian[row][k] / jacobian[k][k];
            for (int col = k+1; col < 6; ++col) jacobian[row][col] -= ratio * jacobian[k][col];
        }
    }
    std::cout << ",\"finite_defect\":" << defect << ",\"finite_determinant\":" << determinant;
}

void Benchmark() {
    using Clock = std::chrono::steady_clock;
    const auto field = Multipoles(6);
    std::cout << "{\"steps\":16,\"particles\":128,\"midpoint_steps\":8,\"threads\":1,\"orders\":[";
    for (int order : {4, 6}) {
        const auto start = Clock::now();
        const auto map = Build(order, field, 16);
        const auto integrated = Clock::now();
        const auto factors = lie::Factorize(order, map);
        const auto factorized = Clock::now();
        std::array<State, 128> particles;
        particles.fill({0.04, 0.02, -0.03, 0.01, 0, 0.02});
        lie::Track(order, factors, particles.data(), particles.size(), 8, 1e-15, 12);
        const auto tracked = Clock::now();
        auto seconds = [](auto a, auto b) { return std::chrono::duration<double>(b-a).count(); };
        if (order == 6) std::cout << ',';
        std::cout << "{\"order\":" << order << ",\"jet_and_integrate_s\":" << seconds(start, integrated)
                  << ",\"factorize_s\":" << seconds(integrated, factorized)
                  << ",\"track_s\":" << seconds(factorized, tracked)
                  << ",\"tracked_x\":" << particles[0][0] << '}';
    }
    std::cout << "]}\n";
}

void OracleProbe() {
    // A pure degree-six normal multipole adds a degree-seven Hamiltonian
    // term. For order six its map correction is a variation along linear drift.
    lie::Field field;
    field.by[6][0] = 1;
    auto map = Build(6, field, 32);
    const auto factors = lie::Factorize(6, map);
    const auto reconstructed = lie::Reconstruct(6, factors);
    const auto px6 = Index(6, {0,6,0,0,0});
    const auto x6 = Index(6, {6,0,0,0,0});
    const auto x7 = Index(7, {7,0,0,0,0});
    const auto x6px = Index(7, {6,1,0,0,0});
    std::cout << "{\"h_x7\":" << lie::Hamiltonian(6, field, 1, 1)[x7]
              << ",\"map_px_from_px6\":" << map[1][px6]
              << ",\"map_x_from_x6\":" << map[0][x6]
              << ",\"reconstructed_px_from_px6\":" << reconstructed[1][px6]
              << ",\"f7_x7\":" << factors.generators.back()[x7]
              << ",\"f7_x6px\":" << factors.generators.back()[x6px] << "}\n";
}

void GeneralOracleProbe() {
    constexpr double curvature = 1.0 / 15, beta = 0.8, segment_length = 0.1;
    lie::Transverse ay{}, as{};
    for (int x = 0; x <= 7; ++x) {
        for (int y = 0; x+y <= 7; ++y) {
            const int degree = x+y;
            const double parity = degree % 2 == 0 ? 1 : -1;
            if (y % 2 != 0)
                ay[x][y] = -parity * (2*x + 3*y + 1) / (11 + 5*x + 7*y);
            else if (degree >= 2)
                as[x][y] = parity * (3*x + 2*y + 2) / (13 + 7*x + 5*y);
        }
    }
    as[1][0] = -curvature;
    const auto h = lie::Hamiltonian(6, ay, as, curvature, 1, beta);
    const auto map = lie::Integrate(6, 0, segment_length, 64, [&](double) { return h; }, orbit_tolerance);
    const std::array<double, 5> direction{1, 0.5, -1.0/3, 0.25, -1.0/6};
    auto contract = [&](const lie::Coefficients& coefficients, int degree) {
        double result = 0;
        for (std::size_t i = lie::Keys(degree - 1).size(); i < lie::Keys(degree).size(); ++i) {
            double value = coefficients[i];
            for (int coordinate = 0; coordinate < 5; ++coordinate)
                value *= std::pow(direction[coordinate], lie::Keys(degree)[i][coordinate]);
            result += value;
        }
        return result;
    };
    std::cout << "{\"h7_direction\":" << contract(h, 7) << ",\"map_taylor\":[";
    for (int degree = 1; degree <= 6; ++degree) {
        if (degree > 1) std::cout << ',';
        std::cout << '[';
        for (int row = 0; row < 5; ++row) {
            if (row > 0) std::cout << ',';
            std::cout << contract(map[row], degree) + (row == 4 && degree == 1 ? 0.2 : 0);
        }
        std::cout << ',' << (degree == 1 ? direction[4] : 0) << ']';
    }
    std::cout << "]}\n";
}

int main(int argc, char** argv) try {
    std::cout << std::setprecision(17);
    if (argc == 2 && std::string(argv[1]) == "--benchmark") {
        Benchmark();
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--oracle") {
        OracleProbe();
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--general-oracle") {
        GeneralOracleProbe();
        return 0;
    }
    const State probe{0.04, 0.02, -0.03, 0.01, 0.07, 0.02};
    auto drift = Build(6, {}, 1);
    const auto reversed = lie::Integrate(6, 0, -length/2, 1,
        [](double) { return lie::Hamiltonian(6, lie::Field{}, 1, 1); }, orbit_tolerance);
    const auto combined = lie::Compose(6, drift, reversed);
    const auto momentum = 1 + probe[5];
    const double ps = std::sqrt(momentum*momentum - probe[1]*probe[1] - probe[3]*probe[3]);
    State exact = probe;
    exact[0] += length * probe[1] / ps;
    exact[2] += length * probe[3] / ps;
    exact[4] += length * (momentum / ps - 1);
    std::cout << "{\"drift_error\":" << Error(exact, lie::Evaluate(6, drift, probe));
    auto half_drift = probe;
    for (int i = 0; i < 6; ++i) half_drift[i] += (exact[i] - probe[i]) / 2;
    std::cout << ",\"composition_error\":" << Error(half_drift, lie::Evaluate(6, combined, probe));
    lie::Field sector;
    sector.curvature = sector.by[0][0] = 0.25;
    State circular{0.08, 0, 0.03, 0, 0.1, 0.02};
    auto sector_exact = circular;
    sector_exact[4] += length * circular[5];
    const auto sector_map = Build(6, sector, 32);
    std::cout << ",\"sector_error\":" << Error(sector_exact, lie::Evaluate(6, sector_map, circular));
    // Intersection of the true circular trajectory and the exit radial ray.
    State bend{0.04, 0.02, 0.03, 0, 0.07, 0.02};
    const double h = sector.curvature, radius = (1 + bend[5]) / h;
    const double entrance_r = 1/h + bend[0];
    const double cx = entrance_r - std::sqrt(radius*radius - bend[1]*bend[1]/(h*h));
    const double cy = bend[1]/h;
    const double angle = h * length;
    const double ct = -cx * std::sin(angle) + cy * std::cos(angle);
    const double exit_r = cx * std::cos(angle) + cy * std::sin(angle) +
        std::sqrt(radius*radius - ct*ct);
    const double swept = angle - std::asin(ct/radius) + std::asin(cy/radius);
    auto bend_exact = bend;
    bend_exact[0] = exit_r - 1/h;
    bend_exact[1] = h * ct;
    bend_exact[4] += radius * swept - length;
    std::cout << ",\"sector_circle_error\":" << Error(bend_exact, lie::Evaluate(6, sector_map, bend));

    const auto field = Multipoles(6);
    const auto coarse = Build(6, field, 8);
    const auto medium = Build(6, field, 16);
    const auto fine = Build(6, field, 32);
    const auto factors = lie::Factorize(6, fine);
    const auto reconstructed = lie::Reconstruct(6, factors);
    std::cout << ",\"raw_formal_defect\":" << PoissonDefect(fine)
              << ",\"reconstructed_formal_defect\":" << PoissonDefect(reconstructed);
    FiniteDefect(factors, probe);
    std::cout << ",\"step_halving\":["
              << Error(lie::Evaluate(6, coarse, probe), lie::Evaluate(6, medium, probe)) << ','
              << Error(lie::Evaluate(6, medium, probe), lie::Evaluate(6, fine, probe)) << ']';
    auto without7 = factors;
    std::fill(without7.generators.back().begin(), without7.generators.back().end(), 0);
    const auto mutated = lie::Reconstruct(6, without7);
    const auto order4 = Build(4, field, 32);
    const auto order5 = Build(5, field, 32);
    std::cout << ",\"amplitudes\":[";
    for (double a : {0.16, 0.08, 0.04}) {
        if (a < 0.16) std::cout << ',';
        State input{a, -a/4, 0, 0, 0, a/3};
        const auto full = Direct(input, 9, 2048);
        const auto field6 = Direct(input, 6, 2048);
        std::cout << "{\"a\":" << a
                  << ",\"map4\":" << Error(field6, lie::Evaluate(4, order4, input))
                  << ",\"map5\":" << Error(field6, lie::Evaluate(5, order5, input))
                  << ",\"map6\":" << Error(field6, lie::Evaluate(6, fine, input))
                  << ",\"map4_exact_field\":" << Error(full, lie::Evaluate(4, order4, input))
                  << ",\"map5_exact_field\":" << Error(full, lie::Evaluate(5, order5, input))
                  << ",\"map6_exact_field\":" << Error(full, lie::Evaluate(6, fine, input))
                  << ",\"step_8_to_16\":" << Error(lie::Evaluate(6, coarse, input), lie::Evaluate(6, medium, input))
                  << ",\"step_16_to_32\":" << Error(lie::Evaluate(6, medium, input), lie::Evaluate(6, fine, input))
                  << ",\"without_f7\":" << Error(field6, lie::Evaluate(6, mutated, input))
                  << ",\"field4\":" << Error(full, Direct(input, 4, 2048))
                  << ",\"field5\":" << Error(full, Direct(input, 5, 2048))
                  << ",\"field6\":" << Error(full, field6)
                  << ",\"direct_step_change\":" << Error(full, Direct(input, 9, 1024)) << '}';
    }
    std::cout << "]}\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
