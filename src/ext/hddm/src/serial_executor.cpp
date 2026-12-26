#include <stdexcept>
#include "hddm/solver.hpp"

namespace radia::hddm {

void Executor::for_each_range(std::size_t count, std::size_t grain, const RangeTask& task) const
{
    if (grain == 0) {
        throw std::invalid_argument("executor grain must be positive");
    }
    for_each(count / grain + (count % grain != 0), [&](std::size_t block, std::size_t worker) {
        const auto first = block * grain;
        const auto remaining = count - first;
        task(first, first + (remaining < grain ? remaining : grain), worker);
    });
}

void SerialExecutor::for_each(std::size_t count, const Task& task) const
{
    for (std::size_t index = 0; index < count; ++index) {
        task(index, 0);
    }
}

Communicator::RankBuffers Communicator::exchange(const RankBuffers& outgoing) const
{
    if (size() != 1 || outgoing.size() != 1) {
        throw std::invalid_argument("rank exchange requires one buffer per rank and a transport");
    }
    return outgoing;
}

} // namespace radia::hddm
