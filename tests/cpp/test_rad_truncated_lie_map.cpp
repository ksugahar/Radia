// Guards: native tensor parity and retention of the degree-seven generator.
#include "rad_truncated_lie_map.h"
#include "rad_lie_map_kernel.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace lie = rad_lie::truncated;

int main() try {
    constexpr double length = 0.125, curvature = 0.125, beta = 0.8;
    constexpr int steps = 4;
    lie::Transverse ay{}, as{};
    ay[1][1] = 0.17;
    ay[2][2] = -0.23;
    as[1][0] = -curvature;
    as[2][0] = 0.21;
    as[1][2] = -0.31;
    as[3][1] = 0.42;
    as[5][0] = -0.11;
    double legacy_ay[36]{}, legacy_as[36]{}, p[36], linear[6], worst;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            legacy_ay[6 * i + j] = ay[i][j];
            legacy_as[6 * i + j] = as[i][j];
        }
    std::array<std::vector<double>, 4> tensors{
        std::vector<double>(36), std::vector<double>(216),
        std::vector<double>(1296), std::vector<double>(7776)};
    rad_lie::CanonicalPoissonMatrix6(p);
    rad_lie::LieMapTensorsFromSpolyArrays(
        legacy_ay, legacy_as, 1, 1, 6, &length, &curvature, 1, 1, 1, beta, 1, p,
        length / steps, steps, 1e-14, tensors[0].data(), tensors[1].data(),
        tensors[2].data(), tensors[3].data(), linear, &worst);
    constexpr int axes[]{0, 1, 2, 3, 5};
    for (int order = 1; order <= 4; ++order) {
        const auto h = lie::Hamiltonian(order, ay, as, curvature, 1, beta);
        const auto map = lie::Integrate(order, 0, length, steps, [&](double) { return h; }, 1e-14);
        double defect = 0;
        for (std::size_t i = 1; i < lie::Keys(order).size(); ++i) {
            const auto key = lie::Keys(order)[i];
            int degree = 0, flat = 0, multiplier = 1, factorial = 1;
            for (int axis = 0; axis < 5; ++axis) {
                for (int pwr = 1; pwr <= key[axis]; ++pwr) {
                    ++degree;
                    flat = 6 * flat + axes[axis];
                    multiplier *= 6;
                    factorial *= pwr;
                }
            }
            for (int row = 0; row < 5; ++row) {
                const int coordinate = row == 4 ? 4 : axes[row];
                const double reference = tensors[degree - 1][coordinate * multiplier + flat] / factorial;
                defect = std::max(defect, std::abs(reference - map[row][i]));
            }
        }
        std::cout << "order " << order << " maximum coefficient difference " << defect << '\n';
        if (!(defect <= 32 * std::numeric_limits<double>::epsilon()))
            throw std::runtime_error("legacy coefficient parity exceeded 32 double epsilons");
    }

    // With By=x^6 and px=delta=0 at input, the order-six impulse is
    // -length*x^6. Lower generators cannot add an x^6 impulse in this case.
    lie::Field field;
    field.by[6][0] = 1;
    const auto h = lie::Hamiltonian(6, field, 1, 1);
    const auto map = lie::Integrate(6, 0, length, 1, [&](double) { return h; }, 1e-14);
    auto factors = lie::Factorize(6, map);
    const auto& keys = lie::Keys(6);
    const auto key = std::find(keys.begin(), keys.end(), lie::Key{6, 0, 0, 0, 0});
    const auto index = static_cast<std::size_t>(key - keys.begin());
    const auto reconstructed = lie::Reconstruct(6, factors);
    const double impulse = reconstructed[1][index];
    std::cout << "degree-six impulse " << impulse << ", expected " << -length << '\n';
    if (!(std::abs(impulse + length) <= 4 * std::numeric_limits<double>::epsilon() * length))
        throw std::runtime_error("degree-seven generator did not reconstruct the analytic impulse");
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
