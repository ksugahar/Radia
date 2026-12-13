#ifndef RAD_PLANAR_CURRENT_QUADRATURE_H
#define RAD_PLANAR_CURRENT_QUADRATURE_H

#include <algorithm>
#include <array>
#include <cstddef>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace radia_planar_current {

using Point = std::array<double, 2>;

inline Point Difference(const double* a, const double* b)
{
    return {a[0] - b[0], a[1] - b[1]};
}

inline double NormSquared(Point a)
{
    return a[0]*a[0] + a[1]*a[1];
}

inline void Accumulate(Point delta, double weight, const double* shapes, std::size_t dofs,
                       double* values)
{
    const double squared = NormSquared(delta);
    if (squared == 0.)
        throw std::runtime_error("Transient current quadrature hit the log-kernel singularity");
    constexpr double inverse_two_pi = 0.15915494309189533577;
    const double scale = weight * inverse_two_pi;
    const double kernel[] = {-0.5 * std::log(squared) * scale,
                             -delta[1] / squared * scale, delta[0] / squared * scale};
    for (std::size_t component = 0; component < 3; ++component)
        for (std::size_t column = 0; column < dofs; ++column)
            values[component*dofs + column] += kernel[component] * shapes[column];
}

inline void Integrate(const double* targets, std::size_t target_count, const double* points,
                      const double* weights, const double* shapes, std::size_t point_count,
                      const double* vertices, const double* inverse, const int* degrees,
                      const double* transform, std::size_t dofs, const double* duffy,
                      std::size_t duffy_count, double diameter, double jacobian, double* output)
{
    std::vector<double> local_shapes(dofs);
    const double far_radius2 = 4 * diameter * diameter;
    const auto reference = [&](Point p) -> Point {
        return {inverse[0]*p[0] + inverse[1]*p[1], inverse[2]*p[0] + inverse[3]*p[1]};
    };
    for (std::size_t i = 0; i < target_count; ++i) {
        const double* target = targets + 2*i;
        double* values = output + 3*dofs*i;
        bool far = true;
        for (std::size_t q = 0; q < point_count && far; ++q)
            far = NormSquared(Difference(target, points + 2*q)) > far_radius2;
        if (far) {
            for (std::size_t q = 0; q < point_count; ++q)
                Accumulate(Difference(target, points + 2*q), weights[q], shapes + q*dofs,
                           dofs, values);
            continue;
        }
        Point anchor{target[0], target[1]};
        const Point ref = reference(Difference(target, vertices));
        if (ref[0] < 0. || ref[1] < 0. || ref[0] + ref[1] > 1.) {
            double best = std::numeric_limits<double>::infinity();
            for (std::size_t vertex = 0; vertex < 3; ++vertex) {
                const double* first = vertices + 2*vertex;
                const Point edge = Difference(vertices + 2*((vertex + 1) % 3), first);
                const Point delta = Difference(target, first);
                const double t = std::clamp((edge[0]*delta[0] + edge[1]*delta[1]) /
                                            NormSquared(edge), 0., 1.);
                const Point closest{first[0] + t*edge[0], first[1] + t*edge[1]};
                const double distance = NormSquared(Difference(closest.data(), target));
                if (distance < best) {
                    best = distance;
                    anchor = closest;
                }
            }
        }
        const Point offset = Difference(anchor.data(), vertices);
        const Point displacement = Difference(target, anchor.data());
        for (std::size_t vertex = 0; vertex < 3; ++vertex) {
            const Point left = Difference(vertices + 2*vertex, anchor.data());
            const Point right = Difference(vertices + 2*((vertex + 1) % 3), anchor.data());
            const double area = std::abs(left[0]*right[1] - left[1]*right[0]);
            if (area <= 16 * std::numeric_limits<double>::epsilon() * jacobian) continue;
            for (std::size_t q = 0; q < duffy_count; ++q) {
                const double r = duffy[3*q], t = duffy[3*q+1];
                const Point shift{r*((1.-t)*left[0] + t*right[0]),
                                  r*((1.-t)*left[1] + t*right[1])};
                const Point p = reference({shift[0] + offset[0], shift[1] + offset[1]});
                std::fill(local_shapes.begin(), local_shapes.end(), 0.);
                for (std::size_t k = 0; k < dofs; ++k) {
                    const double monomial = std::pow(p[0], degrees[2*k]) *
                                            std::pow(p[1], degrees[2*k+1]);
                    for (std::size_t j = 0; j < dofs; ++j)
                        local_shapes[j] += monomial * transform[k*dofs+j];
                }
                Accumulate({displacement[0] - shift[0], displacement[1] - shift[1]},
                           area * duffy[3*q+2], local_shapes.data(), dofs, values);
            }
        }
    }
}

} // namespace radia_planar_current

#endif
