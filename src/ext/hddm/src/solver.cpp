#include <atomic>
#include "collective_phase.hpp"
#include "hddm/solver.hpp"

#include "graph.hpp"
#include "partition.hpp"
#include "gauge.hpp"
#include "input.hpp"
#include "subdomain.hpp"
#include "verification.hpp"

#include <mkl.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace radia::hddm {
namespace {

using namespace detail;
using Clock = std::chrono::steady_clock;

std::uint64_t input_signature(const ElementProblem& p, const Options& options, const Executor& executor, bool rhs_only = false)
{
    std::uint64_t signature = 14695981039346656037ull;
    const auto append = [&](const auto* data, std::size_t count) {
        const auto* bytes = reinterpret_cast<const unsigned char*>(data);
        for (std::size_t i = 0; i < count * sizeof(*data); ++i) {
            signature ^= bytes[i];
            signature *= 1099511628211ull;
        }
    };
    const auto append_view = [&](const auto& view) {
        append(&view.size, 1);
        constexpr std::size_t chunk_bytes = 65536;
        const auto* bytes = reinterpret_cast<const unsigned char*>(view.data);
        const auto size = view.size * sizeof(*view.data);
        std::vector<std::uint64_t> chunks(size / chunk_bytes + (size % chunk_bytes != 0));
        executor.for_each(chunks.size(), [&](std::size_t block, std::size_t) {
            auto hash = std::uint64_t{14695981039346656037ull};
            const auto first = block * chunk_bytes;
            for (auto i = first; i < first + std::min(chunk_bytes, size - first); ++i) {
                hash = (hash ^ bytes[i]) * 1099511628211ull;
            }
            chunks[block] = hash;
        });
        append(chunks.data(), chunks.size());
    };
    if (rhs_only) {
        append_view(p.rhs);
        return signature;
    }
    append_view(p.unknowns);
    append_view(p.vertices);
    append_view(p.unknown_offsets);
    append_view(p.vertex_offsets);
    append_view(p.matrices);
    append_view(p.endpoints);
    append_view(p.coordinates);
    append_view(p.free_flags);
    append_view(p.materials);
    append(&p.material_count, 1);
    append(&p.angular_frequency, 1);
    append(&options.tolerance, 1);
    append(&options.edges_per_subdomain, 1);
    append(&options.dense_limit, 1);
    append(&options.iteration_limit, 1);
    const bool explicit_groups = options.groups.has_value();
    append(&explicit_groups, 1);
    if (explicit_groups) {
        append(options.groups->data(), options.groups->size());
    }
    return signature;
}

double elapsed(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

Vector face_matrix(const Subdomain& sub, const Face& face)
{
    Vector matrix(std::size_t(face.size) * face.size);
    const auto stride = sub.boundary.size();
    for (int j = 0; j < face.size; ++j) {
        for (int i = 0; i < face.size; ++i) {
            matrix[std::size_t(j) * face.size + i] =
                sub.schur[std::size_t(face.begin + j) * stride + face.begin + i];
        }
    }
    return matrix;
}

template<class Work>
void sequential_blas(const Work& work)
{
        const int old = mkl_set_num_threads_local(1);
        try {
            work();
        } catch (...) {
            mkl_set_num_threads_local(old);
            throw;
        }
        mkl_set_num_threads_local(old);
}

void setup_weights(std::vector<Subdomain>& subdomains, const std::vector<int>& owners,
                   const Executor& executor,
                   const Communicator& communicator)
{
    using FaceKey = std::pair<int, int>;
    std::vector<std::map<FaceKey, Face*>> requests;
    Communicator::RankBuffers outgoing;
    const int rank = communicator.rank();
    collective_phase(communicator, [&] {
        requests.resize(communicator.size());
        outgoing.resize(communicator.size());
        for (int part = 0; part < static_cast<int>(subdomains.size()); ++part) {
            if (owners[part] != rank) {
                continue;
            }
            for (auto& face : subdomains[part].faces) {
                const int peer = owners[face.neighbor];
                requests[peer].emplace(FaceKey{part, face.neighbor}, &face);
            }
        }
        executor.for_each(outgoing.size(), [&](std::size_t peer, std::size_t) {
            if (static_cast<int>(peer) == rank) {
                return;
            }
            auto& packet = outgoing[peer];
            std::size_t count = 0;
            for (const auto& [key, face] : requests[peer]) {
                count += std::size_t(face->size) * face->size;
            }
            packet.reserve(count);
            for (const auto& [key, face] : requests[peer]) {
                const auto& sub = subdomains[key.first];
                const auto order = sub.boundary.size();
                for (int column = 0; column < face->size; ++column) {
                    const auto first = sub.schur.begin() +
                        std::size_t(face->begin + column) * order + face->begin;
                    packet.insert(packet.end(), first, first + face->size);
                }
            }
        });
    });
    const auto incoming = communicator.exchange(outgoing);
    struct WeightTask {
        Subdomain* sub;
        Face* face;
        const Subdomain* neighbor;
        const Face* reciprocal;
        int peer;
        std::size_t offset;
    };
    std::vector<WeightTask> tasks;
    collective_phase(communicator, [&] {
        for (int peer = 0; peer < communicator.size(); ++peer) {
            // The sender sorts by its own part first. Reverse the keys locally.
            std::vector<std::pair<FaceKey, Face*>> receive_order;
            receive_order.reserve(requests[peer].size());
            for (const auto& [key, face] : requests[peer]) {
                receive_order.emplace_back(FaceKey{key.second, key.first}, face);
            }
            std::sort(receive_order.begin(), receive_order.end(),
                [](const auto& a, const auto& b) { return a.first < b.first; });
            std::size_t offset = 0;
            for (const auto& [key, face] : receive_order) {
                auto& sub = subdomains[key.second];
                if (peer == rank) {
                    const auto other = requests[rank].find(key);
                    const auto& neighbor = subdomains[key.first];
                    if (other == requests[rank].end() || face->size != other->second->size ||
                        !std::equal(sub.boundary.begin() + face->begin,
                                    sub.boundary.begin() + face->begin + face->size,
                                    neighbor.boundary.begin() + other->second->begin)) {
                        throw std::logic_error("inconsistent reciprocal face");
                    }
                    tasks.push_back({&sub, face, &neighbor, other->second, peer, 0});
                } else {
                    const auto count = std::size_t(face->size) * face->size;
                    if (count > incoming[peer].size() - offset) {
                        throw std::logic_error("truncated reciprocal face packet");
                    }
                    tasks.push_back({&sub, face, nullptr, nullptr, peer, offset});
                    offset += count;
                }
            }
            if (offset != incoming[peer].size()) {
                throw std::logic_error("unexpected reciprocal face data");
            }
        }
        executor.for_each(tasks.size(), [&](std::size_t index, std::size_t) {
            auto& task = tasks[index];
            sequential_blas([&] {
                Vector remote;
                if (task.neighbor) {
                    remote = face_matrix(*task.neighbor, *task.reciprocal);
                } else {
                    const auto first = incoming[task.peer].begin() + task.offset;
                    remote.assign(first, first + std::size_t(task.face->size) * task.face->size);
                }
                task.face->weight = face_weight(
                    face_matrix(*task.sub, *task.face), remote, task.face->size);
            });
        });
    });
}



struct GaugeSchur {
    std::vector<int> boundary;
    Vector map;
    std::unique_ptr<FaceElimination> factor;
    int dual = 0;
};

class Level {
public:
    Level(std::size_t unknowns, const Executor& exec, const Communicator& comm)
        : size(unknowns), executor(exec), communicator(comm)
    {}

    void initialize(const ElementProblem& p, const Options& options,
                    const std::vector<std::vector<int>>& elements, std::size_t depth,
                    const std::vector<int>& assigned_owners,
                    const std::vector<std::size_t>& owned_offsets)
    {
        int primal_count = 0;
        collective_phase(communicator, [&] {
            owners = assigned_owners;
            if (owners.empty()) {
                owners.resize(elements.size());
                for (std::size_t part = 0; part < elements.size(); ++part) {
                    owners[part] = static_cast<int>(part % communicator.size());
                }
            }
        });
        const auto classification_start = Clock::now();
        auto topology = classify(p, elements, executor, owners, communicator);
        repair_primal(p, elements, executor, topology, owners, communicator);
        classification_repair_seconds = elapsed(classification_start);
        collective_phase(communicator, [&] {
            std::vector<std::size_t> dense_offsets;
            if (owned_offsets.empty()) {
                dense_offsets.resize(p.unknown_offsets.size);
                for (std::size_t i = 1; i < dense_offsets.size(); ++i) {
                    const auto width = p.unknown_offsets[i] - p.unknown_offsets[i - 1];
                    dense_offsets[i] = dense_offsets[i - 1] + width * width;
                }
            }
            const auto& matrix_offsets = owned_offsets.empty() ? dense_offsets : owned_offsets;

            subdomains.resize(elements.size());
            const auto factor_start = Clock::now();
            std::vector<AssemblyScratch> scratch(executor.workers());
            std::vector<std::array<double, 4>> timings(executor.workers());
            executor.for_each(elements.size(), [&](std::size_t part, std::size_t worker) {
                if (owners[part] != communicator.rank()) {
                    subdomains[part] = describe_subdomain(topology, static_cast<int>(part));
                    return;
                }
                sequential_blas([&] {
                    subdomains[part] = assemble_subdomain(
                        p, matrix_offsets, elements[part], topology, static_cast<int>(part),
                        scratch[worker], timings[worker]);
                });
            });

            interior_seconds = elapsed(factor_start);
            for (const auto& worker : timings) {
                for (std::size_t phase = 0; phase < worker.size(); ++phase) {
                    assembly_work_seconds[phase] += worker[phase];
                }
            }
            primal_index.assign(size, -1);
            for (const auto kind : {EdgeKind::face, EdgeKind::primal}) {
                for (std::size_t i = 0; i < size; ++i) {
                    if (topology.kind[i] == kind) {
                        interface_edges.push_back(static_cast<int>(i));
                    }
                }
            }
            primal_count = static_cast<int>(
                std::count(topology.kind.begin(), topology.kind.end(), EdgeKind::primal));
            face_count = interface_edges.size() - primal_count;
            for (int i = 0; i < primal_count; ++i) {
                primal_index[interface_edges[face_count + i]] = i;
            }
        });
        const auto weights_start = Clock::now();
        setup_weights(subdomains, owners, executor, communicator);
        weights_seconds = elapsed(weights_start);
        collective_phase(communicator, [&] {
            coarse_unknowns.assign(interface_edges.begin() + face_count, interface_edges.end());
            if (communicator.size() == 1 && (depth != 0 || subdomains.size() <= 64)) {
                const auto gauge_start = Clock::now();
                setup_gauges();
                gauge_seconds = elapsed(gauge_start);
            }
            executor.for_each(subdomains.size(), [&](std::size_t part, std::size_t) {
                Vector{}.swap(subdomains[part].schur);
            });
        });
        const auto layout_start = Clock::now();
        collective_phase(communicator, [&] {
            std::vector<std::vector<int>> participants(size);
            for (std::size_t part = 0; part < subdomains.size(); ++part) {
                for (int unknown : subdomains[part].boundary) {
                    participants[unknown].push_back(owners[part]);
                }
            }
            executor.for_each_range(interface_edges.size(), 512,
                [&](std::size_t first, std::size_t end, std::size_t) {
                    for (auto i = first; i < end; ++i) {
                        auto& ranks = participants[interface_edges[i]];
                        std::sort(ranks.begin(), ranks.end());
                        ranks.erase(std::unique(ranks.begin(), ranks.end()), ranks.end());
                    }
                });
            local_index.assign(size, -1);
            peer_indices.resize(communicator.size());
            for (int unknown : interface_edges) {
                const auto& ranks = participants[unknown];
                if (!std::binary_search(ranks.begin(), ranks.end(), communicator.rank())) {
                    continue;
                }
                const auto index = local_edges.size();
                local_index[unknown] = static_cast<int>(index);
                local_edges.push_back(unknown);
                local_owner.push_back(ranks.front());
                if (ranks.size() > 1) {
                    shared_indices.push_back(index);
                    for (int rank : ranks) {
                        incoming_slots.emplace_back(rank, peer_indices[rank].size());
                        if (rank != communicator.rank()) {
                            peer_indices[rank].push_back(index);
                        }
                    }
                    shared_offsets.push_back(incoming_slots.size());
                }
            }
            work.resize(subdomains.size());
            shared.resize(size);
            coarse_sources.resize(coarse_unknowns.size());
            executor.for_each(subdomains.size(), [&](std::size_t part, std::size_t) {
                const auto& sub = subdomains[part];
                if (!sub.factor) {
                    return;
                }
                auto& scratch = work[part];
                scratch.input.resize(sub.boundary.size());
                scratch.values.resize(sub.boundary.size());
                scratch.output.resize(sub.boundary.size());
                scratch.interior.resize(sub.interior.size());
            });
            for (std::size_t part = 0; part < subdomains.size(); ++part) {
                const auto& sub = subdomains[part];
                if (!sub.factor) {
                    continue;
                }
                for (std::size_t i = 0; i < sub.boundary.size(); ++i) {
                    shared[sub.boundary[i]].emplace_back(part, i);
                }
                const auto& layout = coarse_layout(sub);
                for (std::size_t i = dual_count(sub); i < layout.size(); ++i) {
                    coarse_sources[primal_index[layout[i]]].emplace_back(part, i);
                }
            }
        });
        layout_seconds = elapsed(layout_start);
        primal_count = static_cast<int>(coarse_unknowns.size());
        const int count = static_cast<int>(subdomains.size());
        int parts = 0;
        if (options.groups && depth < options.groups->size()) {
            parts = (*options.groups)[depth];
            if (parts >= count) {
                throw std::invalid_argument("coarse grouping must reduce the number of subdomains");
            }
        } else if (!options.groups && primal_count > 3000 && count >= 16) {
            const int target = std::min(count / 4, std::max(count / 16, primal_count / 1000));
            const int nodes = communicator.node_count();
            if (nodes > 1 && count / 2 >= nodes && (target >= nodes || primal_count > 8000)) {
                parts = std::max(1, static_cast<int>(std::lround(double(target) / nodes))) * nodes;
            } else {
                parts = std::max(target, std::min(8, count / 4));
            }
        }
        if (parts > 0 && primal_count > 0) {
            const auto child_start = Clock::now();
            if (build_child(p, options, depth, parts, primal_count)) {
                coarse_seconds = elapsed(child_start) - child->construction_seconds;
                return;
            }
        }
        if (primal_count > options.dense_limit) {
            throw std::length_error("primal system exceeds the dense limit");
        }
        const auto coarse_start = Clock::now();
        Vector coarse;
        collective_phase(communicator, [&] {
            coarse.resize(std::size_t(primal_count) * primal_count);
            for (const auto& sub : subdomains) {
                if (!sub.factor) {
                    continue;
                }
                const auto& layout = coarse_layout(sub);
                const auto dual = dual_count(sub);
                const auto local_count = layout.size() - dual;
                for (std::size_t j = 0; j < local_count; ++j) {
                    const int column = primal_index[layout[dual + j]];
                    for (std::size_t i = 0; i < local_count; ++i) {
                        const int row = primal_index[layout[dual + i]];
                        coarse[std::size_t(column) * primal_count + row] +=
                            coarse_factor(sub).coarse[j * local_count + i];
                    }
                }
            }
        });
        if (communicator.size() > 1) {
            communicator.sum(coarse);
        }
        coarse_seconds = elapsed(coarse_start);
        collective_phase(communicator, [&] {
            if (communicator.node_leader()) {
                const auto top_start = Clock::now();
                sequential_blas([&] {
                    top = std::make_unique<DenseFactor>(std::move(coarse), primal_count, &executor);
                });
                top_seconds = elapsed(top_start);
            }
        });
    }

    void gauge_counts(std::vector<std::size_t>& counts, std::vector<double>& timings,
                      std::vector<std::array<double, 4>>& phases, std::vector<GaugeFloor>& floors,
                      std::vector<std::array<double, 5>>& details, std::vector<double>& layouts) const
    {
        layouts.push_back(layout_seconds);
        floors.push_back(gauge_floor);
        counts.push_back(coarse_unknowns.size() - (interface_edges.size() - face_count));
        timings.push_back(gauge_seconds);
        phases.push_back({interior_seconds, weights_seconds, coarse_seconds, top_seconds});
        details.push_back({classification_repair_seconds, assembly_work_seconds[0],
                           assembly_work_seconds[1], assembly_work_seconds[2],
                           assembly_work_seconds[3]});
        if (child) {
            child->gauge_counts(counts, timings, phases, floors, details, layouts);
        }
    }

    void expand(const Vector& rhs, const Vector& compact, Vector& full, bool assemble_global = true) const
    {
        collective_phase(communicator, [&] {
            scatter(compact, full);
            executor.for_each(subdomains.size(), [&](std::size_t part, std::size_t) {
                if (owners[part] == communicator.rank()) {
                    sequential_blas([&] { subdomains[part].expand(rhs, full, work[part].interior); });
                }
            });
            if (!assemble_global) {
                return;
            }
            executor.for_each_range(local_edges.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
                for (auto i = range_first; i < range_end; ++i) {
                    if (local_owner[i] != communicator.rank()) {
                        full[local_edges[i]] = Complex{};
                    }
                }
            });
        });
        if (assemble_global && communicator.size() > 1) {
            communicator.sum(full);
        }
    }

    void scatter(const Vector& compact, Vector& full) const
    {
        executor.for_each_range(local_edges.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
            for (auto i = range_first; i < range_end; ++i) {
                full[local_edges[i]] = compact[i];
            }
        });
    }

    Complex inner(const Vector& left, const Vector& right) const
    {
        constexpr std::size_t grain = 4096;
        Complex value{};
        Vector partial;
        collective_phase(communicator, [&] {
            partial.resize((left.size() + grain - 1) / grain);
            executor.for_each(partial.size(), [&](std::size_t block, std::size_t) {
                const auto first = block * grain;
                const auto end = std::min(first + grain, left.size());
                for (std::size_t i = first; i < end; ++i) {
                    if (local_owner[i] == communicator.rank()) {
                        partial[block] += std::conj(left[i]) * right[i];
                    }
                }
            });
            for (auto entry : partial) {
                value += entry;
            }
            partial.assign(1, value);
        });
        if (communicator.size() > 1) {
            const auto start = Clock::now();
            communicator.sum(partial);
            communication_seconds += elapsed(start);
        }
        return partial.front();
    }

    void project(const std::vector<Vector>& basis, const Vector& value, Vector& projection) const
    {
        constexpr std::size_t grain = 4096;
        const auto blocks = (value.size() + grain - 1) / grain;
        const auto columns = basis.size();
        Vector partial;
        collective_phase(communicator, [&] {
            partial.resize(blocks * columns);
            executor.for_each(blocks, [&](std::size_t block, std::size_t) {
                const auto first = block * grain;
                const auto last = std::min(first + grain, value.size());
                for (std::size_t j = 0; j < columns; ++j) {
                    Complex sum{};
                    for (auto i = first; i < last; ++i) {
                        if (local_owner[i] == communicator.rank()) {
                            sum += std::conj(basis[j][i]) * value[i];
                        }
                    }
                    partial[block * columns + j] = sum;
                }
            });
            std::fill(projection.begin(), projection.end(), Complex{});
            for (std::size_t block = 0; block < blocks; ++block) {
                for (std::size_t j = 0; j < columns; ++j) {
                    projection[j] += partial[block * columns + j];
                }
            }
        });
        if (communicator.size() > 1) {
            const auto start = Clock::now();
            communicator.sum(projection);
            communication_seconds += elapsed(start);
        }
    }

    double coarse_time() const { return coarse_solve_seconds; }
    double communication_time() const {
        return communication_seconds + (child ? child->communication_time() : 0);
    }

    Vector condense(const Vector& rhs, bool local_rhs = false) const
    {
        Vector compact_rhs;
        collective_phase(communicator, [&] {
            executor.for_each(subdomains.size(), [&](std::size_t part, std::size_t) {
                if (subdomains[part].factor) {
                    auto& scratch = work[part];
                    sequential_blas([&] { subdomains[part].condense(rhs, scratch.interior, scratch.output); });
                }
            });
            compact_rhs.resize(local_edges.size());
            assemble_interface(compact_rhs, &rhs, local_rhs);
        });
        if (communicator.size() > 1) {
            exchange_interface(compact_rhs);
        }
        return compact_rhs;
    }

    void apply(const Vector& input, Vector& output) const
    {
        collective_phase(communicator, [&] {
            executor.for_each(subdomains.size(), [&](std::size_t part, std::size_t) {
                if (subdomains[part].factor) {
                    auto& scratch = work[part];
                    sequential_blas([&] {
                        const auto& sub = subdomains[part];
                        for (std::size_t i = 0; i < sub.boundary.size(); ++i) {
                            scratch.input[i] = input[local_index[sub.boundary[i]]];
                        }
                        sub.apply(scratch.input, scratch.output, scratch.interior);
                    });
                }
            });
            output.resize(local_edges.size());
            assemble_interface(output);
        });
        if (communicator.size() > 1) {
            exchange_interface(output);
        }
    }

    void precondition(const Vector& input, Vector& output) const
    {
        Vector primal;
        collective_phase(communicator, [&] {
            primal.resize(coarse_unknowns.size());
            executor.for_each_range(local_edges.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
                for (auto i = range_first; i < range_end; ++i) {
                    const int index = primal_index[local_edges[i]];
                    if (index >= 0 && static_cast<std::size_t>(index) < interface_edges.size() - face_count &&
                        local_owner[i] == communicator.rank()) {
                        primal[index] = input[i];
                    }
                }
            });
            for_subdomain([&](const Subdomain& sub, Work& scratch) {
                const auto* gauge = gauge_for(sub);
                const auto& factor = coarse_factor(sub);
                const int dual = dual_count(sub);
                const int n = static_cast<int>(sub.boundary.size());
                for (int i = 0; i < sub.face_size; ++i) {
                    scratch.input[i] = input[local_index[sub.boundary[i]]];
                }
                std::fill(scratch.values.begin(), scratch.values.end(), Complex{});
                if (gauge) {
                    multiply(CblasTrans, sub.face_size, n, gauge->map.data(),
                             scratch.input.data(), scratch.values.data(), 1, 0);
                } else {
                    for (const auto& face : sub.faces) {
                        multiply(CblasTrans, face.size, face.size, face.weight.data(),
                            scratch.input.data() + face.begin, scratch.values.data() + face.begin, 1, 0);
                    }
                }
                multiply(CblasTrans, dual, n - dual, factor.extension.data(),
                    scratch.values.data(), scratch.values.data() + dual, -1, 1);
                factor.factor.solve(scratch.values.data());
            });
            executor.for_each_range(primal.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
                for (auto i = range_first; i < range_end; ++i) {
                    for (const auto& [part, column] : coarse_sources[i]) {
                        primal[i] += work[part].values[column];
                    }
                }
            });
        });
        const auto coarse_start = Clock::now();
        if (child) {
            Vector correction;
            Vector condensed;
            condensed = child->condense(primal, true);
            child->precondition(condensed, correction);
            Vector expanded;
            collective_phase(communicator, [&] { expanded.resize(primal.size()); });
            child->expand(primal, correction, expanded, false);
            primal = std::move(expanded);
        } else {
            if (communicator.size() > 1) {
                const auto start = Clock::now();
                communicator.sum(primal);
                communication_seconds += elapsed(start);
            }
            std::exception_ptr failure;
            try {
                if (top) {
                    top->solve(primal.data());
                }
            } catch (...) {
                failure = std::current_exception();
            }
            communicator.synchronize_error(failure);
            const auto start = Clock::now();
            communicator.broadcast_from_leader(primal);
            communication_seconds += elapsed(start);
        }
        coarse_solve_seconds += elapsed(coarse_start);
        collective_phase(communicator, [&] {
            for_subdomain([&](const Subdomain& sub, Work& scratch) {
                const auto* gauge = gauge_for(sub);
                const auto& factor = coarse_factor(sub);
                const auto& layout = coarse_layout(sub);
                const int dual = dual_count(sub);
                const int n = static_cast<int>(layout.size());
                for (int i = dual; i < n; ++i) {
                    scratch.values[i] = primal[primal_index[layout[i]]];
                }
                multiply(CblasNoTrans, dual, n - dual, factor.extension.data(),
                    scratch.values.data() + dual, scratch.values.data(), -1, 1);
                std::fill(scratch.output.begin(), scratch.output.end(), Complex{});
                if (gauge) {
                    multiply(CblasNoTrans, sub.face_size, n, gauge->map.data(),
                        scratch.values.data(), scratch.output.data(), 1, 0);
                } else {
                    for (const auto& face : sub.faces) {
                        multiply(CblasNoTrans, face.size, face.size, face.weight.data(),
                            scratch.values.data() + face.begin, scratch.output.data() + face.begin, 1, 0);
                    }
                }
            });
            output.resize(local_edges.size());
            assemble_interface(output);
            executor.for_each_range(local_edges.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
                for (auto i = range_first; i < range_end; ++i) {
                    const int index = primal_index[local_edges[i]];
                    if (index >= 0 && static_cast<std::size_t>(index) < interface_edges.size() - face_count) {
                        output[i] = local_owner[i] == communicator.rank() ? primal[index] : Complex{};
                    }
                }
            });
        });
        if (communicator.size() > 1) {
            exchange_interface(output);
        }
    }
private:
    struct Work {
        Vector input, values, output, interior;
    };
    using Sources = std::vector<std::vector<std::pair<std::size_t, std::size_t>>>;
    mutable std::vector<Work> work;
    Sources shared, coarse_sources;
    mutable double coarse_solve_seconds = 0, communication_seconds = 0;
    std::vector<int> local_index, local_edges, local_owner;
    std::vector<std::vector<std::size_t>> peer_indices;
    std::vector<std::size_t> shared_indices, shared_offsets{0};
    std::vector<std::pair<int, std::size_t>> incoming_slots;

    void exchange_interface(Vector& values) const
    {
        Communicator::RankBuffers outgoing;
        collective_phase(communicator, [&] {
            outgoing.resize(peer_indices.size());
            executor.for_each(peer_indices.size(), [&](std::size_t rank, std::size_t) {
                auto& packet = outgoing[rank];
                packet.reserve(peer_indices[rank].size());
                for (auto index : peer_indices[rank]) {
                    packet.push_back(values[index]);
                }
            });
        });
        const auto start = Clock::now();
        const auto incoming = communicator.exchange(outgoing);
        communication_seconds += elapsed(start);
        collective_phase(communicator, [&] {
            for (std::size_t rank = 0; rank < peer_indices.size(); ++rank) {
                if (incoming[rank].size() != peer_indices[rank].size()) {
                    throw std::runtime_error("inconsistent interface exchange");
                }
            }
            // Sum only shared entries, in the same rank order on each participant.
            executor.for_each_range(shared_indices.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
                for (auto i = range_first; i < range_end; ++i) {
                    auto& value = values[shared_indices[i]];
                    Complex sum{};
                    for (auto k = shared_offsets[i]; k < shared_offsets[i + 1]; ++k) {
                        const auto [rank, slot] = incoming_slots[k];
                        sum += rank == communicator.rank() ? value : incoming[rank][slot];
                    }
                    value = sum;
                }
            });
        });
    }


    template<class Kernel>
    void for_subdomain(const Kernel& kernel) const
    {
        executor.for_each(subdomains.size(), [&](std::size_t part, std::size_t) {
            if (subdomains[part].factor) {
                sequential_blas([&] { kernel(subdomains[part], work[part]); });
            }
        });
    }

    void assemble_interface(Vector& output, const Vector* rhs = nullptr, bool local_rhs = false) const
    {
        executor.for_each_range(output.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
            for (auto i = range_first; i < range_end; ++i) {
                const int unknown = local_edges[i];
                Complex value = rhs && (local_rhs || communicator.rank() == local_owner[i]) ? (*rhs)[unknown] : Complex{};
                for (const auto& [part, column] : shared[unknown]) {
                    value += work[part].output[column];
                }
                output[i] = value;
            }
        });
    }

    static void multiply(CBLAS_TRANSPOSE transpose, int rows, int columns,
                         const Complex* matrix, const Complex* input, Complex* output,
                         Complex alpha, Complex beta)
    {
        if (rows && columns) {
            cblas_zgemv(CblasColMajor, transpose, rows, columns, &alpha, matrix,
                        rows, input, 1, &beta, output, 1);
        }
    }

    const GaugeSchur* gauge_for(const Subdomain& sub) const
    {
        if (gauges.empty()) {
            return nullptr;
        }
        const auto& gauge = gauges[&sub - subdomains.data()];
        return gauge.factor ? &gauge : nullptr;
    }

    const std::vector<int>& coarse_layout(const Subdomain& sub) const
    {
        const auto* gauge = gauge_for(sub);
        return gauge ? gauge->boundary : sub.boundary;
    }

    int dual_count(const Subdomain& sub) const
    {
        const auto* gauge = gauge_for(sub);
        return gauge ? gauge->dual : sub.face_size;
    }

    const FaceElimination& coarse_factor(const Subdomain& sub) const
    {
        const auto* gauge = gauge_for(sub);
        return gauge ? *gauge->factor : *sub.face_factor;
    }

public:
    void record_local_work(Result& result) const {
        const auto rank = communicator.rank();
        auto unknowns = local_edges.size();
        int parts = 0;
        for (std::size_t part = 0; part < subdomains.size(); ++part) {
            if (owners[part] == rank) {
                ++parts;
                unknowns += subdomains[part].interior.size();
            }
        }
        result.subdomains_per_rank.assign(communicator.size(), 0);
        result.unknowns_per_rank.assign(communicator.size(), 0);
        result.subdomains_per_rank[rank] = parts;
        result.unknowns_per_rank[rank] = static_cast<int>(unknowns);
    }

    void record_factor_storage(Result& result) const {
        result.subdomains_per_level.push_back(subdomains.size());
        for (const auto& sub : subdomains) {
            if (sub.factor) result.factor_bytes += sub.factor->allocated_bytes();
            if (sub.face_factor) result.factor_bytes += sub.face_factor->allocated_bytes();
        }
        for (const auto& gauge : gauges)
            if (gauge.factor) result.factor_bytes += gauge.factor->allocated_bytes();
        if (top) result.factor_bytes += top->allocated_bytes();
        if (child) child->record_factor_storage(result);
    }

    std::size_t factor_entries(bool real_only = false) const {
        std::size_t total = child ? child->factor_entries(real_only) : 0;
        for (const auto& sub : subdomains) {
            if (sub.factor) {
                total += real_only ? sub.factor->real_entries() : sub.factor->stored_entries();
            }
        }
        return total;
    }

private:
    double construction_seconds = 0;
    double layout_seconds = 0, gauge_seconds = 0, classification_repair_seconds = 0;
    std::array<double, 4> assembly_work_seconds{};
    GaugeFloor gauge_floor;
    double interior_seconds = 0, weights_seconds = 0, coarse_seconds = 0, top_seconds = 0;

    void setup_gauges()
    {
        std::vector<std::map<int, GaugeBasis>> bases(subdomains.size());
        struct FacePair {
            std::size_t subdomain, face, neighbor, peer_face;
        };
        std::vector<FacePair> pairs;
        for (std::size_t s = 0; s < subdomains.size(); ++s) {
            const auto& sub = subdomains[s];
            for (std::size_t f = 0; f < sub.faces.size(); ++f) {
                const auto& face = sub.faces[f];
                if (face.neighbor <= static_cast<int>(s)) {
                    continue;
                }
                const auto& peer = subdomains[face.neighbor];
                const auto other = std::find_if(peer.faces.begin(), peer.faces.end(),
                    [&](const Face& candidate) { return candidate.neighbor == static_cast<int>(s); });
                if (other == peer.faces.end()) {
                    throw std::runtime_error("missing peer gauge face");
                }
                pairs.push_back({s, f, static_cast<std::size_t>(face.neighbor),
                                 static_cast<std::size_t>(other - peer.faces.begin())});
            }
        }
        std::vector<GaugeBasis> pair_bases(pairs.size());
        std::vector<GaugeFloor> face_floors(pairs.size());
        {
            std::vector<std::vector<GaugeFace>> faces(subdomains.size());
            executor.for_each(subdomains.size(), [&](std::size_t s, std::size_t) {
                sequential_blas([&] { faces[s] = gauge_faces(subdomains[s]); });
            });
            executor.for_each(pairs.size(), [&](std::size_t index, std::size_t) {
                const auto& pair = pairs[index];
                const int size = subdomains[pair.subdomain].faces[pair.face].size;
                sequential_blas([&] {
                    const auto components = gauge_components(faces[pair.subdomain][pair.face],
                        faces[pair.neighbor][pair.peer_face], size, true, nullptr, &face_floors[index]);
                    if (!components.empty()) {
                        pair_bases[index] = gauge_basis(components, size);
                    }
                });
            });
        }
        if (!face_floors.empty()) {
            gauge_floor.raw_minimum = face_floors.front().raw_minimum;
        }
        for (const auto& statistics : face_floors) {
            gauge_floor.raw_minimum = std::min(gauge_floor.raw_minimum, statistics.raw_minimum);
            gauge_floor.floor = std::max(gauge_floor.floor, statistics.floor);
            gauge_floor.raised += statistics.raised;
        }
        for (std::size_t index = 0; index < pairs.size(); ++index) {
            auto& basis = pair_bases[index];
            if (basis.pivots.empty()) {
                continue;
            }
            const auto& pair = pairs[index];
            const auto& sub = subdomains[pair.subdomain];
            const auto& face = sub.faces[pair.face];
            for (int pivot : basis.pivots) {
                const int unknown = sub.boundary[face.begin + pivot];
                primal_index[unknown] = static_cast<int>(coarse_unknowns.size());
                coarse_unknowns.push_back(unknown);
            }
            bases[pair.subdomain].emplace(face.begin, basis);
            bases[pair.neighbor].emplace(
                subdomains[pair.neighbor].faces[pair.peer_face].begin, std::move(basis));
        }
        gauges.resize(subdomains.size());
        executor.for_each(subdomains.size(), [&](std::size_t s, std::size_t) {
            if (bases[s].empty()) {
                return;
            }
            sequential_blas([&] {
                const auto& sub = subdomains[s];
                auto& gauge = gauges[s];
                const auto n = static_cast<int>(sub.boundary.size());
                std::vector<int> columns;
                for (int j = 0; j < n; ++j) {
                    if (primal_index[sub.boundary[j]] < 0) {
                        columns.push_back(j);
                    }
                }
                gauge.dual = static_cast<int>(columns.size());
                for (int j = 0; j < n; ++j) {
                    if (primal_index[sub.boundary[j]] >= 0) {
                        columns.push_back(j);
                    }
                }
                std::vector<int> reordered(n);
                for (int j = 0; j < n; ++j) {
                    reordered[columns[j]] = j;
                    gauge.boundary.push_back(sub.boundary[columns[j]]);
                }
                const auto multiply_real = [](const Complex* source, int rows, int width,
                                              const double* basis, Complex* output) {
                    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans,
                        2 * rows, width, width, 1.0, reinterpret_cast<const double*>(source),
                        2 * rows, basis, width, 0.0, reinterpret_cast<double*>(output), 2 * rows);
                };
                Vector work = sub.schur;
                std::vector<const double*> real_bases(sub.faces.size(), nullptr);
                for (std::size_t f = 0; f < sub.faces.size(); ++f) {
                    const auto& face = sub.faces[f];
                    const auto found = bases[s].find(face.begin);
                    if (found == bases[s].end()) {
                        continue;
                    }
                    const auto* basis = found->second.transform.data();
                    real_bases[f] = basis;
                    const auto offset = std::size_t(face.begin) * n;
                    multiply_real(sub.schur.data() + offset, n, face.size, basis,
                                  work.data() + offset);
                }
                Vector transposed(work.size());
                for (int j = 0; j < n; ++j) {
                    for (int i = 0; i < n; ++i) {
                        transposed[std::size_t(j) * n + i] = work[std::size_t(i) * n + j];
                    }
                }
                work = transposed;
                for (std::size_t f = 0; f < sub.faces.size(); ++f) {
                    const auto& face = sub.faces[f];
                    const auto& basis = real_bases[f];
                    if (basis != nullptr) {
                        const auto offset = std::size_t(face.begin) * n;
                        multiply_real(transposed.data() + offset, n, face.size,
                                      basis, work.data() + offset);
                    }
                }
                for (int j = 0; j < n; ++j) {
                    for (int i = 0; i < n; ++i) {
                        transposed[std::size_t(j) * n + i] =
                            work[std::size_t(columns[j]) * n + columns[i]];
                    }
                }
                gauge.factor = std::make_unique<FaceElimination>(transposed, gauge.dual, n - gauge.dual);
                gauge.map.resize(std::size_t(n) * sub.face_size);
                for (std::size_t f = 0; f < sub.faces.size(); ++f) {
                    const auto& face = sub.faces[f];
                    const auto& basis = real_bases[f];
                    const Complex* weights = face.weight.data();
                    if (basis != nullptr) {
                        work.resize(std::size_t(face.size) * face.size);
                        multiply_real(weights, face.size, face.size, basis, work.data());
                        weights = work.data();
                    }
                    for (int j = 0; j < face.size; ++j) {
                        std::copy_n(weights + std::size_t(j) * face.size, face.size,
                            gauge.map.data() + std::size_t(reordered[face.begin + j]) *
                                sub.face_size + face.begin);
                    }
                }
            });
        });
    }

    bool build_child(const ElementProblem& p, const Options& options,
                     std::size_t depth, int parts, int primal_count)
    {
        bool reduced = false;
        std::vector<std::vector<int>> groups;
        std::vector<int> group_owners;
        std::vector<std::size_t> local_offsets;
        std::vector<int> unknowns, vertices;
        std::vector<std::size_t> offsets, vertex_offsets;
        std::vector<std::array<int, 2>> endpoints;
        std::vector<unsigned char> free_flags;
        Vector matrices;
        collective_phase(communicator, [&] {
            offsets.push_back(0);
            vertex_offsets.push_back(0);
            free_flags.assign(primal_count, 1);
            Graph graph{{0}, {}};
            std::vector<int> weights, edge_weights, element_owners;
            for (std::size_t i = 0; i < coarse_unknowns.size(); ++i) {
                auto endpoints_i = p.endpoints[coarse_unknowns[i]];
                if (i >= interface_edges.size() - face_count) {
                    endpoints_i[1] = endpoints_i[0];
                }
                endpoints.push_back(endpoints_i);
            }
            std::vector<int> child_element(subdomains.size(), -1);
            for (std::size_t i = 0; i < subdomains.size(); ++i) {
                const auto& sub = subdomains[i];
                const auto& layout = coarse_layout(sub);
                const auto dual = dual_count(sub);
                const auto width = layout.size() - dual;
                if (width == 0) {
                    continue;
                }
                child_element[i] = static_cast<int>(weights.size());
                weights.push_back(static_cast<int>(width));
                element_owners.push_back(owners[i]);
                local_offsets.push_back(matrices.size());
                std::vector<int> local_vertices;
                for (std::size_t j = dual; j < layout.size(); ++j) {
                    const int index = primal_index[layout[j]];
                    unknowns.push_back(index);
                    const auto [a, b] = endpoints[index];
                    local_vertices.push_back(a);
                    local_vertices.push_back(b);
                }
                std::sort(local_vertices.begin(), local_vertices.end());
                local_vertices.erase(std::unique(local_vertices.begin(), local_vertices.end()),
                                     local_vertices.end());
                vertices.insert(vertices.end(), local_vertices.begin(), local_vertices.end());
                vertex_offsets.push_back(vertices.size());
                offsets.push_back(unknowns.size());
                if (sub.face_factor) {
                    const auto& coarse = coarse_factor(sub).coarse;
                    matrices.insert(matrices.end(), coarse.begin(), coarse.end());
                }
            }
            for (std::size_t i = 0; i < subdomains.size(); ++i) {
                if (child_element[i] < 0) {
                    continue;
                }
                for (const auto& face : subdomains[i].faces) {
                    const int neighbor = child_element[face.neighbor];
                    if (neighbor >= 0) {
                        graph.neighbors.push_back(neighbor);
                        edge_weights.push_back(face.size);
                    }
                }
                graph.offsets.push_back(static_cast<int>(graph.neighbors.size()));
            }
            std::vector<std::vector<int>> by_rank(communicator.size());
            for (std::size_t e = 0; e < element_owners.size(); ++e) {
                by_rank[element_owners[e]].push_back(static_cast<int>(e));
            }
            std::vector<int> quotas(communicator.size());
            int assigned = 0;
            for (int rank = 0; rank < communicator.size(); ++rank) {
                if (!by_rank[rank].empty()) {
                    quotas[rank] = 1;
                    ++assigned;
                }
            }
            while (assigned < std::min(parts, static_cast<int>(weights.size()))) {
                int best = -1;
                double load = 0;
                for (int rank = 0; rank < communicator.size(); ++rank) {
                    if (by_rank[rank].size() > static_cast<std::size_t>(quotas[rank])) {
                        const double candidate = double(by_rank[rank].size()) / quotas[rank];
                        if (candidate > load) {
                            best = rank;
                            load = candidate;
                        }
                    }
                }
                ++quotas[best];
                ++assigned;
            }
            for (int rank = 0; rank < communicator.size(); ++rank) {
                if (quotas[rank] == 0) {
                    continue;
                }
                Graph local_graph{{0}, {}};
                std::vector<int> local_weights, local_edge_weights;
                std::vector<int> local_index(weights.size(), -1);
                for (int e : by_rank[rank]) {
                    local_index[e] = static_cast<int>(local_weights.size());
                    local_weights.push_back(weights[e]);
                }
                for (int e : by_rank[rank]) {
                    for (int k = graph.offsets[e]; k < graph.offsets[e + 1]; ++k) {
                        const int neighbor = local_index[graph.neighbors[k]];
                        if (neighbor >= 0) {
                            local_graph.neighbors.push_back(neighbor);
                            local_edge_weights.push_back(edge_weights[k]);
                        }
                    }
                    local_graph.offsets.push_back(static_cast<int>(local_graph.neighbors.size()));
                }
                const auto labels = partition_graph(local_graph, quotas[rank],
                    local_weights, 30, local_edge_weights);
                std::vector<std::vector<int>> local_groups(quotas[rank]);
                for (std::size_t e = 0; e < labels.size(); ++e) {
                    local_groups[labels[e]].push_back(by_rank[rank][e]);
                }
                for (auto& group : local_groups) {
                    if (!group.empty()) {
                        groups.push_back(std::move(group));
                        group_owners.push_back(rank);
                    }
                }
            }
            reduced = !groups.empty() && groups.size() < subdomains.size();
        });
        if (!reduced) {
            return false;
        }
        Vector rhs;
        collective_phase(communicator, [&] {
            rhs.resize(primal_count);
            child = std::make_unique<Level>(rhs.size(), executor, communicator);
        });
        ElementProblem problem{};
        problem.unknowns = {unknowns.data(), unknowns.size()};
        problem.vertices = {vertices.data(), vertices.size()};
        problem.unknown_offsets = {offsets.data(), offsets.size()};
        problem.vertex_offsets = {vertex_offsets.data(), vertex_offsets.size()};
        problem.matrices = {matrices.data(), matrices.size()};
        problem.endpoints = {endpoints.data(), endpoints.size()};
        problem.coordinates = p.coordinates;
        problem.free_flags = {free_flags.data(), free_flags.size()};
        problem.rhs = {rhs.data(), rhs.size()};
        const auto construction_start = Clock::now();
        child->initialize(problem, options, groups, depth + 1, group_owners, local_offsets);
        child->construction_seconds = elapsed(construction_start);
        return true;
    }

    std::size_t size;
    const Executor& executor;
    const Communicator& communicator;
    std::vector<Subdomain> subdomains;
    std::vector<int> interface_edges, primal_index, owners;
    std::size_t face_count = 0;
    std::vector<GaugeSchur> gauges;
    std::vector<int> coarse_unknowns;
    std::unique_ptr<DenseFactor> top;
    std::unique_ptr<Level> child;
};

} // namespace

struct PreparedSolver::Impl {
    ElementProblem p;
    Options options;
    const Executor& executor;
    const Communicator& communicator;
    ElementProblem local_problem;
    std::vector<std::size_t> owned_offsets;
    Result setup;
    std::unique_ptr<Level> level;

    Impl(const ElementProblem& problem, const Options& opts, const Executor& exec,
         const Communicator& comm)
        : p(problem), options(opts), executor(exec), communicator(comm)
    {
        p.rhs = {};
    }

    void prepare();
    Result run(View<Complex> source);
};

PreparedSolver::PreparedSolver(const ElementProblem& p, const Options& options,
                               const Executor& executor, const Communicator& communicator)
{
    const auto start = Clock::now();
    std::uint64_t signature = 0;
    collective_phase(communicator, [&] {
        validate(p, options, executor);
        impl = std::make_unique<Impl>(p, options, executor, communicator);
        if (communicator.size() > 1)
            signature = input_signature(p, options, executor);
    });
    if (communicator.size() > 1)
        communicator.require_consistent(signature);
    impl->setup.input_seconds = elapsed(start);
}

PreparedSolver::~PreparedSolver() = default;

void PreparedSolver::Impl::prepare()
{
    if (level)
        return;
    Result result;
    result.input_seconds = setup.input_seconds;
    const auto partition_start = Clock::now();
    owned_offsets.clear();
    std::vector<std::vector<int>> elements;
    std::vector<int> first_owners;
    elements = partition(p, options, executor, communicator, first_owners, result);
    collective_phase(communicator, [&] {
        local_problem = p;
        result.partition_seconds = elapsed(partition_start);
        result.partition_other_seconds = result.partition_seconds - result.graph_incidence_seconds
            - result.coarse_partition_seconds - result.refinement_seconds - result.classification_seconds;
        const auto matrix_start = Clock::now();
        if (communicator.size() > 1) {
            const auto count = p.unknown_offsets.size - 1;
            std::vector<std::size_t> offsets(count + 1);
            for (std::size_t e = 0; e < count; ++e) {
                const auto width = p.unknown_offsets[e + 1] - p.unknown_offsets[e];
                offsets[e + 1] = offsets[e] + width * width;
            }
            owned_offsets.assign(count, std::numeric_limits<std::size_t>::max());
            for (std::size_t part = 0; part < elements.size(); ++part) {
                if (first_owners[part] == communicator.rank()) {
                    for (int e : elements[part]) {
                        owned_offsets[e] = offsets[e];
                    }
                }
            }
        }
        result.matrix_preparation_seconds = elapsed(matrix_start);
    });
    std::unique_ptr<Level> candidate;
    const auto setup_start = Clock::now();
    collective_phase(communicator, [&] {
        candidate = std::make_unique<Level>(local_problem.free_flags.size, executor, communicator);
    });
    candidate->initialize(local_problem, options, elements, 0, first_owners, {});
    collective_phase(communicator, [&] {
        candidate->gauge_counts(result.gauge_components_per_level, result.gauge_setup_seconds_per_level,
                            result.setup_phases_per_level, result.gauge_floor_per_level,
                            result.setup_details_per_level, result.setup_layout_seconds_per_level);
        result.interior_factor_entries = candidate->factor_entries();
        result.real_interior_factor_entries = candidate->factor_entries(true);
        result.setup_seconds = elapsed(setup_start);
        candidate->record_local_work(result);
        candidate->record_factor_storage(result);
        result.setup_other_seconds = result.setup_seconds;
        for (std::size_t i = 0; i < result.setup_phases_per_level.size(); ++i) {
            const auto& phases = result.setup_phases_per_level[i];
            result.setup_other_seconds -= std::accumulate(phases.begin(), phases.end(), 0.0)
                + result.setup_details_per_level[i][0] + result.gauge_setup_seconds_per_level[i]
                + result.setup_layout_seconds_per_level[i];
        }
    });
    communicator.sum(result.subdomains_per_rank);
    communicator.sum(result.unknowns_per_rank);
    setup = std::move(result);
    level = std::move(candidate);
}

Result PreparedSolver::Impl::run(View<Complex> source)
{
    Vector rhs;
    double rhs_norm = 0;
    std::uint64_t signature = 0;
    ElementProblem problem;
    collective_phase(communicator, [&] {
        if (source.size != p.free_flags.size || (source.size && !source.data))
            throw std::invalid_argument("inconsistent RHS size or data");
        if (source.size)
            rhs.assign(source.data, source.data + source.size);
        for (std::size_t i = 0; i < rhs.size(); ++i) {
            if (!std::isfinite(rhs[i].real()) || !std::isfinite(rhs[i].imag()))
                throw std::invalid_argument("non-finite RHS");
            if (p.free_flags[i])
                rhs_norm = std::hypot(rhs_norm, std::abs(rhs[i]));
        }
        if (communicator.size() > 1) {
            problem.rhs = source;
            signature = input_signature(problem, options, executor, true);
        }
    });
    if (communicator.size() > 1)
        communicator.require_consistent(signature);
    if (rhs_norm != 0) {
        prepare();
    }
    Result result;
    collective_phase(communicator, [&] {
        result = setup;
        result.solution.resize(source.size);
        problem = p;
        problem.rhs = source;
    });
    if (rhs_norm == 0) {
        verify_solution(problem, result, owned_offsets, communicator, executor);
        return result;
    }
    const auto solve_start = Clock::now();

    Apply op, prec;
    InnerProduct inner;
    Projection projection;
    IterationObserver observer;
    double previous_coarse = level->coarse_time();
    double previous_communication = level->communication_time();
    collective_phase(communicator, [&] {
        op = [&](const Vector& input, Vector& output) {
            const auto start = Clock::now();
            level->apply(input, output);
            collective_phase(communicator, [&] { result.operator_seconds.push_back(elapsed(start)); });
        };
        prec = [&](const Vector& input, Vector& output) {
            const auto start = Clock::now();
            level->precondition(input, output);
            collective_phase(communicator, [&] { result.preconditioner_seconds.push_back(elapsed(start)); });
        };
        inner = [&](const Vector& left, const Vector& right) {
            return level->inner(left, right);
        };
        projection = [&](const std::vector<Vector>& basis, const Vector& value, Vector& output) {
            level->project(basis, value, output);
        };
        observer = [&](double orthogonalization, double outside_kernels) {
            const auto coarse = level->coarse_time();
            const auto communication = level->communication_time();
            result.iteration_coarse_seconds.push_back(coarse - previous_coarse);
            result.iteration_communication_seconds.push_back(communication - previous_communication);
            result.iteration_orthogonalization_seconds.push_back(orthogonalization);
            result.iteration_outside_kernels_seconds.push_back(outside_kernels);
            previous_coarse = coarse;
            previous_communication = communication;
        };
    });
    Vector residual, correction;
    double previous = std::numeric_limits<double>::infinity();
    Result best;
    collective_phase(communicator, [&] {
        best.solution = result.solution;
        best.material_heat.resize(p.material_count);
    });
    best.true_residual = 1;
    result.stop_reason = StopReason::cycle_limit;
    for (int cycle = 0; cycle < 4 && result.iterations < options.iteration_limit; ++cycle) {
        const Vector& current_rhs = cycle == 0 ? rhs : residual;
        Vector compact_rhs, interface_solution;
        compact_rhs = level->condense(current_rhs);
        const double target = (cycle == 0 ? 0.95 : 0.5) * options.tolerance * rhs_norm;
        sequential_blas([&] {
            result.iterations += fgmres(op, prec, inner, compact_rhs,
                target, options.iteration_limit - result.iterations, interface_solution,
                communicator, executor, &result.orthogonalization_seconds, projection, observer);
        });
        if (cycle == 0) {
            level->expand(current_rhs, interface_solution, result.solution);
        } else {
            collective_phase(communicator, [&] {
                // Expansion sums rank contributions into a fresh zeroed buffer.
                correction.assign(rhs.size(), Complex{});
            });
            level->expand(current_rhs, interface_solution, correction);
            collective_phase(communicator, [&] {
                executor.for_each_range(rhs.size(), 512, [&](std::size_t range_first, std::size_t range_end, std::size_t) {
                    for (auto i = range_first; i < range_end; ++i) {
                        result.solution[i] += correction[i];
                    }
                });
            });
        }
        const auto verify_start = Clock::now();
        residual = verify_solution(problem, result, owned_offsets, communicator, executor);
        result.verification_seconds += elapsed(verify_start);
        if (result.true_residual <= options.tolerance) {
            result.stop_reason = StopReason::converged;
            break;
        }
        if (result.true_residual < best.true_residual) {
            collective_phase(communicator, [&] {
                best.solution = result.solution;
                best.material_heat = result.material_heat;
            });
            best.rhs_dot_solution = result.rhs_dot_solution;
            best.true_residual = result.true_residual;
        }
        if (result.true_residual >= previous) {
            result.stop_reason = StopReason::stagnated;
            break;
        }
        previous = result.true_residual;
    }
    if (result.stop_reason == StopReason::cycle_limit && result.iterations >= options.iteration_limit) {
        result.stop_reason = StopReason::iteration_limit;
    }
    if (result.stop_reason != StopReason::converged && best.true_residual < result.true_residual) {
        result.solution.swap(best.solution);
        result.material_heat.swap(best.material_heat);
        result.rhs_dot_solution = best.rhs_dot_solution;
        result.true_residual = best.true_residual;
    }
    result.best_residual = result.true_residual;
    result.solve_seconds = elapsed(solve_start);
    return result;
}

Result PreparedSolver::Solve(View<Complex> rhs)
{
    return impl->run(rhs);
}

Result solve(const ElementProblem& p, const Options& options,
             const Executor& executor, const Communicator& communicator)
{
    PreparedSolver prepared(p, options, executor, communicator);
    return prepared.Solve(p.rhs);
}

} // namespace radia::hddm
