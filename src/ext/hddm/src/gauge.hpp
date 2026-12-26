#pragma once

#include "subdomain.hpp"

namespace radia::hddm::detail {

struct GaugeFace {
    std::vector<double> fixed;
    std::vector<double> relaxed;
};

std::vector<GaugeFace> gauge_faces(const Subdomain& subdomain);
std::vector<std::vector<double>> gauge_components(const GaugeFace& first,
                                                  const GaugeFace& second, int size,
                                                  bool screen = true, int* inertia = nullptr,
                                                  GaugeFloor* statistics = nullptr);

struct GaugeBasis {
    std::vector<int> pivots;
    // Column-major map from constrained coordinates to original face coordinates.
    std::vector<double> transform;
};

GaugeBasis gauge_basis(const std::vector<std::vector<double>>& components, int size);

} // namespace radia::hddm::detail
