#include "graph.hpp"
#include "collective_phase.hpp"
#include <map>
#include <numeric>
#include "topology.hpp"

#include <algorithm>

namespace radia::hddm::detail {
namespace {

void sort_unique(std::vector<int>& indices)
{
    std::sort(indices.begin(), indices.end());
    indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
}

} // namespace

Topology classify(const ElementProblem& p,
                  const std::vector<std::vector<int>>& elements,
                  const Executor& executor, const std::vector<int>& owners,
                  const Communicator& comm)
{
    Topology topology;
    std::vector<std::vector<int>> local_vertices;
    collective_phase(comm, [&] {
    topology.local_edges.resize(elements.size());
    topology.kind.assign(p.free_flags.size, EdgeKind::absent);
    topology.first_part.assign(p.free_flags.size, -1);
    topology.second_part.assign(p.free_flags.size, -1);
    local_vertices.resize(elements.size());

    executor.for_each(elements.size(), [&](std::size_t part, std::size_t) {
        if (owners[part] != comm.rank()) {
            return;
        }
        auto& edges = topology.local_edges[part];
        auto& vertices = local_vertices[part];
        for (const int e : elements[part]) {
            for (auto i = p.unknown_offsets[e]; i < p.unknown_offsets[e + 1]; ++i) {
                const int edge = p.unknowns[i];
                if (p.free_flags[edge]) {
                    edges.push_back(edge);
                }
            }
            for (auto i = p.vertex_offsets[e]; i < p.vertex_offsets[e + 1]; ++i) {
                vertices.push_back(p.vertices[i]);
            }
        }
        sort_unique(edges);
        sort_unique(vertices);
    });

    });
    if (comm.size() > 1) {
        Communicator::RankBuffers outgoing;
        collective_phase(comm, [&] {
            std::vector<Complex> packed;
            for (std::size_t part = 0; part < elements.size(); ++part) {
                for (const int edge : topology.local_edges[part]) {
                    packed.emplace_back(part, edge);
                }
            }
            outgoing.assign(comm.size(), packed);
            outgoing[comm.rank()].clear();
        });
        const auto incoming = comm.exchange(outgoing);
        collective_phase(comm, [&] {
            for (const auto& packed : incoming) {
                for (const auto entry : packed) {
                    topology.local_edges[static_cast<std::size_t>(entry.real())]
                        .push_back(static_cast<int>(entry.imag()));
                }
            }
        });
    }
    std::vector<int> multiplicity, vertex_multiplicity;
    collective_phase(comm, [&] {
    multiplicity.resize(p.free_flags.size);
    vertex_multiplicity.resize(p.coordinates.size);
    executor.for_each_range(p.free_flags.size, 8192, [&](auto first, auto end, auto) {
        for (std::size_t part = 0; part < elements.size(); ++part) {
            const auto& edges = topology.local_edges[part];
            for (auto it = std::lower_bound(edges.begin(), edges.end(), static_cast<int>(first));
                 it != edges.end() && static_cast<std::size_t>(*it) < end; ++it) {
                const int edge = *it;
                const int count = multiplicity[edge]++;
                if (count == 0) {
                    topology.first_part[edge] = static_cast<int>(part);
                } else if (count == 1) {
                    topology.second_part[edge] = static_cast<int>(part);
                }
            }
        }
    });
    executor.for_each_range(p.coordinates.size, 8192, [&](auto first, auto end, auto) {
        for (const auto& vertices : local_vertices) {
            for (auto it = std::lower_bound(vertices.begin(), vertices.end(), static_cast<int>(first));
                 it != vertices.end() && static_cast<std::size_t>(*it) < end; ++it) {
                ++vertex_multiplicity[*it];
            }
        }
    });

    });
    if (comm.size() > 1) {
        comm.sum(vertex_multiplicity);
    }
    collective_phase(comm, [&] {
    std::vector<unsigned char> wire_vertex(p.coordinates.size);
    std::vector<unsigned char> fixed_vertex(p.coordinates.size);
    for (std::size_t edge = 0; edge < p.endpoints.size; ++edge) {
        const auto [a, b] = p.endpoints[edge];
        if (!p.free_flags[edge]) {
            if (a != b) {
                fixed_vertex[a] = fixed_vertex[b] = 1;
            }
        } else if (multiplicity[edge] >= 3) {
            if (a != b) {
                wire_vertex[a] = wire_vertex[b] = 1;
            }
            topology.kind[edge] = EdgeKind::primal;
        } else if (multiplicity[edge] == 2) {
            topology.kind[edge] = EdgeKind::face;
        } else if (multiplicity[edge] == 1) {
            topology.kind[edge] = EdgeKind::interior;
        }
    }

    std::vector<unsigned char> isolated_corner(p.coordinates.size);
    executor.for_each_range(p.coordinates.size, 512, [&](auto first, auto end, auto) {
        for (auto v = first; v < end; ++v) {
            isolated_corner[v] = vertex_multiplicity[v] >= 3 &&
                                 !wire_vertex[v] && !fixed_vertex[v];
        }
    });
    executor.for_each_range(p.endpoints.size, 512, [&](auto first, auto end, auto) {
        for (auto edge = first; edge < end; ++edge) {
            if (topology.kind[edge] != EdgeKind::face) {
                continue;
            }
            const auto [a, b] = p.endpoints[edge];
            if (a == b) {
                continue;
            }
            const int marked = wire_vertex[a] + wire_vertex[b] +
                               fixed_vertex[a] + fixed_vertex[b];
            if (marked >= 2 || isolated_corner[a] || isolated_corner[b]) {
                topology.kind[edge] = EdgeKind::primal;
            }
        }
    });
    });
    return topology;
}

std::vector<int> subdomain_owners(const Topology& topology,
                                  const std::vector<std::vector<int>>& elements, int ranks)
{
    if (elements.size() <= static_cast<std::size_t>(ranks)) {
        std::vector<int> owners(elements.size());
        std::iota(owners.begin(), owners.end(), 0);
        return owners;
    }
    std::vector<std::map<int, int>> links(elements.size());
    for (std::size_t i = 0; i < topology.kind.size(); ++i) {
        if (topology.kind[i] == EdgeKind::face) {
            const auto first = topology.first_part[i];
            const auto second = topology.second_part[i];
            ++links[first][second];
            ++links[second][first];
        }
    }
    Graph graph{{0}, {}};
    std::vector<int> weights, face_weights;
    for (std::size_t part = 0; part < elements.size(); ++part) {
        weights.push_back(static_cast<int>(elements[part].size()));
        for (const auto& [neighbor, count] : links[part]) {
            graph.neighbors.push_back(neighbor);
            face_weights.push_back(count);
        }
        graph.offsets.push_back(static_cast<int>(graph.neighbors.size()));
    }
    return partition_graph(graph, ranks, weights, 30, face_weights);
}

} // namespace radia::hddm::detail
