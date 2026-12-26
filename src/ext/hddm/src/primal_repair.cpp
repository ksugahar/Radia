#include "topology.hpp"
#include "collective_phase.hpp"

#include <algorithm>
#include <map>
#include <numeric>
#include <utility>

namespace radia::hddm::detail {

void repair_primal(const ElementProblem& p,
                   const std::vector<std::vector<int>>& elements,
                   const Executor& executor, Topology& topology,
                   const std::vector<int>& owners, const Communicator& comm)
{
    using Arc = std::pair<int, int>;
    std::vector<std::vector<int>> additions;
    std::vector<std::map<int, int>> indices;
    std::vector<unsigned char> active;
    collective_phase(comm, [&] {
        additions.resize(elements.size());
        indices.resize(elements.size());
        active.resize(elements.size(), 1);
    });
    for (int round = 0; round < 6; ++round) {
        collective_phase(comm, [&] {
        executor.for_each(elements.size(), [&](std::size_t part, std::size_t) {
            auto& promote = additions[part];
            promote.clear();
            if (owners[part] != comm.rank() || !active[part]) {
                return;
            }
            auto& index = indices[part];
            if (round == 0) {
                for (int e : elements[part]) {
                    for (auto j = p.vertex_offsets[e]; j < p.vertex_offsets[e + 1]; ++j) {
                        index.try_emplace(p.vertices[j], static_cast<int>(index.size()));
                    }
                }
            }
            std::vector<int> parent(index.size());
            std::iota(parent.begin(), parent.end(), 0);
            std::vector<bool> marked(index.size());
            const auto root = [&](int v) {
                while (parent[v] != v) {
                    parent[v] = parent[parent[v]];
                    v = parent[v];
                }
                return v;
            };
            const auto connect = [&](int edge) {
                const auto [a, b] = p.endpoints[edge];
                if (a == b) {
                    return;
                }
                const int u = index.at(a);
                const int v = index.at(b);
                marked[u] = marked[v] = true;
                parent[root(u)] = root(v);
            };
            for (int e : elements[part]) {
                for (auto j = p.unknown_offsets[e]; j < p.unknown_offsets[e + 1]; ++j) {
                    const int edge = p.unknowns[j];
                    if (!p.free_flags[edge]) {
                        connect(edge);
                    }
                }
            }
            for (const int edge : topology.local_edges[part]) {
                if (topology.kind[edge] == EdgeKind::primal) {
                    connect(edge);
                }
            }
            const auto components = [&] {
                std::map<int, int> counts;
                for (std::size_t i = 0; i < marked.size(); ++i) {
                    if (marked[i]) {
                        ++counts[root(static_cast<int>(i))];
                    }
                }
                return counts;
            };
            auto counts = components();
            if (counts.size() <= 1) {
                return;
            }
            std::vector<std::vector<Arc>> graph(index.size());
            for (const int edge : topology.local_edges[part]) {
                if (topology.kind[edge] != EdgeKind::face) {
                    continue;
                }
                const auto [a, b] = p.endpoints[edge];
                if (a != b) {
                    const int u = index.at(a);
                    const int v = index.at(b);
                    graph[u].emplace_back(v, edge);
                    graph[v].emplace_back(u, edge);
                }
            }
            while (counts.size() > 1) {
                auto smallest = counts.begin();
                for (auto it = counts.begin(); it != counts.end(); ++it) {
                    if (it->second < smallest->second) {
                        smallest = it;
                    }
                }
                std::vector<int> from(index.size(), -2);
                std::vector<int> via(index.size(), -1);
                std::vector<int> queue;
                for (std::size_t i = 0; i < marked.size(); ++i) {
                    if (marked[i] && root(static_cast<int>(i)) == smallest->first) {
                        from[i] = -1;
                        queue.push_back(static_cast<int>(i));
                    }
                }
                int destination = -1;
                for (std::size_t i = 0; i < queue.size() && destination < 0; ++i) {
                    for (const auto& [next, edge] : graph[queue[i]]) {
                        if (from[next] != -2) {
                            continue;
                        }
                        from[next] = queue[i];
                        via[next] = edge;
                        if (marked[next]) {
                            destination = next;
                            break;
                        }
                        queue.push_back(next);
                    }
                }
                if (destination < 0) {
                    counts.erase(smallest);
                    continue;
                }
                for (int node = destination; from[node] >= 0; node = from[node]) {
                    promote.push_back(via[node]);
                    connect(via[node]);
                }
                counts = components();
            }
        });
        });
        Communicator::RankBuffers outgoing;
        std::vector<Complex> promoted;
        collective_phase(comm, [&] {
            for (const auto& edges : additions) {
                promoted.insert(promoted.end(), edges.begin(), edges.end());
            }
            if (comm.size() > 1) {
                outgoing.assign(comm.size(), promoted);
                outgoing[comm.rank()].clear();
            }
        });
        if (comm.size() > 1) {
            const auto incoming = comm.exchange(outgoing);
            collective_phase(comm, [&] {
                for (const auto& edges : incoming) {
                    promoted.insert(promoted.end(), edges.begin(), edges.end());
                }
            });
        }
        if (promoted.empty()) {
            break;
        }
        std::fill(active.begin(), active.end(), 0);
        for (const auto value : promoted) {
            const int edge = static_cast<int>(value.real());
            topology.kind[edge] = EdgeKind::primal;
            active[topology.first_part[edge]] = 1;
            active[topology.second_part[edge]] = 1;
        }
    }
}

} // namespace radia::hddm::detail
