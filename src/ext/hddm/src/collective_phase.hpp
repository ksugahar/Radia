#pragma once

#include "hddm/solver.hpp"

namespace radia::hddm::detail {

template<class Work>
void collective_phase(const Communicator& communicator, Work&& work)
{
    std::exception_ptr failure;
    try {
        work();
    } catch (...) {
        failure = std::current_exception();
    }
    communicator.synchronize_error(failure);
}

} // namespace radia::hddm::detail
