#include "input.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace radia::hddm::detail {
namespace {

template<class T>
void check_view(View<T> view)
{
    if (view.size != 0 && view.data == nullptr) {
        throw std::invalid_argument("null data in nonempty problem view");
    }
}

void check_offsets(View<std::size_t> offsets, std::size_t size)
{
    if (offsets.size == 0 || offsets[0] != 0 ||
        offsets[offsets.size - 1] != size) {
        throw std::invalid_argument("invalid element offset boundaries");
    }
    for (std::size_t i = 1; i < offsets.size; ++i) {
        if (offsets[i] <= offsets[i - 1]) {
            throw std::invalid_argument("empty element or invalid offset order");
        }
    }
}

void check_index(int index, std::size_t size)
{
    if (index < 0 || static_cast<std::size_t>(index) >= size) {
        throw std::invalid_argument("element or endpoint index out of range");
    }
}

void check_finite(double value)
{
    if (!std::isfinite(value)) {
        throw std::invalid_argument("nonfinite problem data");
    }
}

} // namespace

void validate(const ElementProblem& problem, const Options& options, const Executor& executor)
{
    const auto& p = problem;
    if (!std::isfinite(options.tolerance) || options.tolerance <= 0 ||
        options.edges_per_subdomain <= 0 || options.dense_limit <= 0 ||
        options.iteration_limit <= 0) {
        throw std::invalid_argument("invalid solver options");
    }
    if (options.groups) {
        for (int count : *options.groups) {
            if (count < 2) {
                throw std::invalid_argument("each explicit level needs at least two groups");
            }
        }
    }

    check_view(p.unknowns);
    check_view(p.vertices);
    check_view(p.unknown_offsets);
    check_view(p.vertex_offsets);
    check_view(p.matrices);
    check_view(p.endpoints);
    check_view(p.coordinates);
    check_view(p.free_flags);

    check_offsets(p.unknown_offsets, p.unknowns.size);
    check_offsets(p.vertex_offsets, p.vertices.size);
    if (p.unknown_offsets.size < 2 || p.unknown_offsets.size != p.vertex_offsets.size ||
        p.free_flags.size != p.endpoints.size) {
        throw std::invalid_argument("inconsistent element or unknown counts");
    }
    const std::size_t elements = p.unknown_offsets.size - 1;
    constexpr auto index_limit = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (elements >= index_limit || p.free_flags.size >= index_limit ||
        p.coordinates.size >= index_limit) {
        throw std::length_error("problem exceeds supported index range");
    }

    std::size_t remaining = p.matrices.size;
    for (std::size_t e = 0; e < elements; ++e) {
        const std::size_t width = p.unknown_offsets[e + 1] - p.unknown_offsets[e];
        if (width >= index_limit || width > std::numeric_limits<std::size_t>::max() / width ||
            width > remaining / width) {
            throw std::invalid_argument("short element matrix buffer or unsupported element width");
        }
        remaining -= width * width;
    }
    if (remaining != 0) {
        throw std::invalid_argument("extra entries after final element matrix");
    }

    const auto scan = [&](std::size_t size, const auto& check) {
        constexpr std::size_t grain = 4096;
        executor.for_each((size + grain - 1) / grain, [&](std::size_t block, std::size_t) {
            for (auto i = block * grain; i < std::min(size, (block + 1) * grain); ++i) {
                check(i);
            }
        });
    };
    scan(p.unknowns.size, [&](std::size_t i) {
        check_index(p.unknowns[i], p.free_flags.size);
    });
    scan(p.vertices.size, [&](std::size_t i) {
        check_index(p.vertices[i], p.coordinates.size);
    });
    scan(p.free_flags.size, [&](std::size_t i) {
        for (int vertex : p.endpoints[i]) {
            check_index(vertex, p.coordinates.size);
        }
        if (p.free_flags[i] > 1) {
            throw std::invalid_argument("free flags must be zero or one");
        }
    });
    scan(p.coordinates.size, [&](std::size_t i) {
        for (double coordinate : p.coordinates[i]) {
            check_finite(coordinate);
        }
    });
}

} // namespace radia::hddm::detail
