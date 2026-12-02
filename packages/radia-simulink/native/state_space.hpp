#pragma once

#include <cstddef>
#include <limits>
#include <vector>

namespace radia::simulink {

struct NativeStateSpaceHandle {
    enum class Kind { Static, PeriodicAngleFamily };

    Kind kind = Kind::Static;
    std::size_t state_size = 0;
    std::size_t input_size = 0;
    std::size_t output_size = 0;
    std::size_t linear_output_size = 0;
    std::size_t snapshot_count = 1;
    double period = 0.0;
    double last_coordinate = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> grid;
    std::vector<double> A;
    std::vector<double> B;
    std::vector<double> C;
    std::vector<double> D;
    std::vector<double> Q;
    std::vector<double> R;
    std::vector<double> S;
    std::vector<double> initial_state;
    std::vector<double> state;
    std::size_t step_count = 0;
};

struct PeriodicInterpolation {
    std::size_t lower = 0;
    std::size_t upper = 0;
    double alpha = 0.0;
    double coordinate = 0.0;
};

struct StateSpaceEvaluation {
    std::vector<double> input;
    PeriodicInterpolation interpolation;
};

PeriodicInterpolation StateSpaceFamilyInterpolation(
    const NativeStateSpaceHandle& holder, double coordinate);
std::vector<double> StateSpaceOutput(
    const NativeStateSpaceHandle& holder,
    const StateSpaceEvaluation& evaluation);
void StateSpaceUpdate(NativeStateSpaceHandle& holder,
                      const StateSpaceEvaluation& evaluation);

}
