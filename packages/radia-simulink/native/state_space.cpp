#include "state_space.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <utility>

namespace radia::simulink {

PeriodicInterpolation StateSpaceFamilyInterpolation(
    const NativeStateSpaceHandle& holder, double coordinate) {
    if (!std::isfinite(coordinate))
        throw std::invalid_argument("coordinate must be finite");
    const double origin = holder.grid.front();
    double offset = std::fmod(coordinate - origin, holder.period);
    if (offset < 0.0)
        offset += holder.period;
    const double wrapped = origin + offset;
    const auto upper_it = std::upper_bound(
        holder.grid.begin(), holder.grid.end(), wrapped);
    if (upper_it == holder.grid.end()) {
        const std::size_t lower = holder.snapshot_count - 1;
        const double width = origin + holder.period - holder.grid[lower];
        return {lower, 0, (wrapped - holder.grid[lower]) / width, wrapped};
    }
    const std::size_t upper = static_cast<std::size_t>(
        std::distance(holder.grid.begin(), upper_it));
    if (upper == 0)
        return {0, 1, 0.0, wrapped};
    const std::size_t lower = upper - 1;
    const double width = holder.grid[upper] - holder.grid[lower];
    return {lower, upper, (wrapped - holder.grid[lower]) / width, wrapped};
}

static double StateSpaceFamilyValue(const NativeStateSpaceHandle& holder,
                             const std::vector<double>& values,
                             std::size_t columns, std::size_t row,
                             std::size_t column,
                             const PeriodicInterpolation& interpolation) {
    const auto index = [&](std::size_t snapshot) {
        return (row * columns + column) * holder.snapshot_count + snapshot;
    };
    return (1.0 - interpolation.alpha) * values[index(interpolation.lower)] +
           interpolation.alpha * values[index(interpolation.upper)];
}

std::vector<double> StateSpaceOutput(
    const NativeStateSpaceHandle& holder,
    const StateSpaceEvaluation& evaluation) {
    const bool family =
        holder.kind == NativeStateSpaceHandle::Kind::PeriodicAngleFamily;
    const auto& input = evaluation.input;
    const auto& interpolation = evaluation.interpolation;
    std::vector<double> output(holder.output_size, 0.0);
    for (std::size_t row = 0; row < holder.linear_output_size; ++row) {
        for (std::size_t col = 0; col < holder.state_size; ++col) {
            const double value = family
                ? StateSpaceFamilyValue(holder, holder.C, holder.state_size,
                                        row, col, interpolation)
                : holder.C[row * holder.state_size + col];
            output[row] += value * holder.state[col];
        }
        for (std::size_t col = 0; col < holder.input_size; ++col) {
            const double value = family
                ? StateSpaceFamilyValue(holder, holder.D, holder.input_size,
                                        row, col, interpolation)
                : holder.D[row * holder.input_size + col];
            output[row] += value * input[col];
        }
    }
    if (!family)
        return output;

    double torque = 0.0;
    for (std::size_t row = 0; row < holder.state_size; ++row) {
        for (std::size_t col = 0; col < holder.state_size; ++col)
            torque += 0.5 * holder.state[row] *
                StateSpaceFamilyValue(holder, holder.Q, holder.state_size,
                                      row, col, interpolation) *
                holder.state[col];
        for (std::size_t col = 0; col < holder.input_size; ++col)
            torque += holder.state[row] *
                StateSpaceFamilyValue(holder, holder.R, holder.input_size,
                                      row, col, interpolation) * input[col];
    }
    for (std::size_t row = 0; row < holder.input_size; ++row)
        for (std::size_t col = 0; col < holder.input_size; ++col)
            torque += 0.5 * input[row] *
                StateSpaceFamilyValue(holder, holder.S, holder.input_size,
                                      row, col, interpolation) * input[col];
    output[holder.linear_output_size] = torque;
    return output;
}

void StateSpaceUpdate(NativeStateSpaceHandle& holder,
                      const StateSpaceEvaluation& evaluation) {
    const bool family =
        holder.kind == NativeStateSpaceHandle::Kind::PeriodicAngleFamily;
    const auto& input = evaluation.input;
    const auto& interpolation = evaluation.interpolation;
    std::vector<double> next_state(holder.state_size, 0.0);
    for (std::size_t row = 0; row < holder.state_size; ++row) {
        for (std::size_t col = 0; col < holder.state_size; ++col)
            next_state[row] +=
                (family
                     ? StateSpaceFamilyValue(holder, holder.A,
                                             holder.state_size, row, col,
                                             interpolation)
                     : holder.A[row * holder.state_size + col]) *
                holder.state[col];
        for (std::size_t col = 0; col < holder.input_size; ++col)
            next_state[row] +=
                (family
                     ? StateSpaceFamilyValue(holder, holder.B,
                                             holder.input_size, row, col,
                                             interpolation)
                     : holder.B[row * holder.input_size + col]) *
                input[col];
    }
    holder.state = std::move(next_state);
    holder.last_coordinate = family
        ? interpolation.coordinate
        : std::numeric_limits<double>::quiet_NaN();
    ++holder.step_count;
}

}
