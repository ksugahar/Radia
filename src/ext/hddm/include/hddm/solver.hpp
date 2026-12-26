#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <exception>
#include <optional>
#include <memory>
#include <vector>
#include <stdexcept>

namespace radia::hddm {

using Complex = std::complex<double>;

template<class T>
struct View {
    const T* data = nullptr;
    std::size_t size = 0;

    const T& operator[](std::size_t index) const { return data[index]; }
};

struct ElementProblem {
    View<int> unknowns;
    View<int> vertices;
    View<std::size_t> unknown_offsets;
    View<std::size_t> vertex_offsets;
    // Row-major square element matrices, concatenated in element order.
    View<Complex> matrices;
    // Equal endpoints identify an algebraic unknown without edge connectivity.
    View<std::array<int, 2>> endpoints;
    View<std::array<double, 3>> coordinates;
    View<unsigned char> free_flags;
    View<Complex> rhs;
    View<int> materials;
    std::size_t material_count = 0;
    double angular_frequency = 0;
    // Optional source for rank-owned matrices. When set, matrices must be empty.
    // Called on the solving thread with a global element index and a row-major
    // output buffer of width squared entries. The buffer lasts for the call.
};

struct Options {
    double tolerance = 1e-8;
    int edges_per_subdomain = 1000;
    // nullopt selects automatic grouping. An empty list selects a dense top.
    std::optional<std::vector<int>> groups;
    int dense_limit = 20000;
    int iteration_limit = 120;
};

enum class StopReason { converged, stagnated, iteration_limit, cycle_limit };

struct GaugeFloor {
    double raw_minimum = 0;
    double floor = 0;
    std::size_t raised = 0;
};

struct Result {
    std::vector<Complex> solution;
    int iterations = 0;
    double true_residual = 0;
    double best_residual = 0;
    StopReason stop_reason = StopReason::converged;
    double input_seconds = 0;
    double graph_seconds = 0;
    double graph_incidence_seconds = 0;
    double graph_rows_seconds = 0;
    double graph_pack_seconds = 0;
    double partition_other_seconds = 0;
    double setup_other_seconds = 0;
    std::vector<double> setup_layout_seconds_per_level;
    double matrix_preparation_seconds = 0;
    std::uint64_t graph_counted_rows = 0;
    std::uint64_t graph_candidate_visits = 0;
    std::uint64_t graph_accepted_neighbors = 0;
    std::uint64_t graph_reused_rows = 0;
    std::uint64_t partition_label_hash = 0;
    double center_split_seconds = 0;
    double block_graph_seconds = 0;
    std::size_t interior_factor_entries = 0;
    std::size_t real_interior_factor_entries = 0;
    double partition_metis_wait_seconds = 0;
    double partition_metis_work_seconds = 0;
    double coarse_metis_seconds = 0;
    double coarse_refinement_seconds = 0;
    double coarse_partition_seconds = 0;
    double refinement_seconds = 0;
    double classification_seconds = 0;
    double partition_seconds = 0;
    // Level-zero work by MPI rank. Shared unknowns count once on each participating rank.
    std::vector<int> subdomains_per_rank, unknowns_per_rank;
    double setup_seconds = 0;
    double solve_seconds = 0;
    double verification_seconds = 0;
    double orthogonalization_seconds = 0;
    std::vector<double> operator_seconds, preconditioner_seconds;
    std::vector<double> iteration_coarse_seconds;
    std::vector<double> iteration_communication_seconds;
    std::vector<double> iteration_orthogonalization_seconds;
    std::vector<double> iteration_outside_kernels_seconds;
    // Interior assembly and factorization, weights, coarse assembly, top factor.
    std::vector<std::array<double, 4>> setup_phases_per_level;
    // Classification wall time followed by worker-seconds for assembly, ordering,
    // interior factorization and face elimination on this rank.
    std::vector<std::array<double, 5>> setup_details_per_level;
    // Local factor allocations, including face, gauge and top factors.
    std::size_t factor_bytes = 0;
    std::vector<std::size_t> subdomains_per_level;
    std::size_t peak_bytes = 0;
    Complex rhs_dot_solution{};
    std::vector<double> material_heat;
    std::vector<std::size_t> gauge_components_per_level;
    std::vector<double> gauge_setup_seconds_per_level;
    std::vector<GaugeFloor> gauge_floor_per_level;
};

class Executor {
public:
    using Task = std::function<void(std::size_t index, std::size_t worker)>;

    using RangeTask = std::function<void(std::size_t first, std::size_t end, std::size_t worker)>;

    // Grain is positive. Ranges partition [0, count) and inherit for_each semantics.
    void for_each_range(std::size_t count, std::size_t grain, const RangeTask& task) const;

    virtual ~Executor() = default;
    virtual std::size_t workers() const noexcept = 0;
    // Each index is visited once. Worker IDs are below workers(), and
    // simultaneous invocations use distinct IDs. Join before rethrowing.
    virtual void for_each(std::size_t count, const Task& task) const = 0;
};

class SerialExecutor final : public Executor {
public:
    std::size_t workers() const noexcept override { return 1; }
    void for_each(std::size_t count, const Task& task) const override;
};

class Communicator {
public:
    virtual ~Communicator() = default;
    virtual int rank() const noexcept = 0;
    virtual int size() const noexcept = 0;
    virtual int node_count() const noexcept { return 1; }
    virtual bool node_leader() const noexcept { return true; }
    virtual void synchronize_error(std::exception_ptr failure) const
    {
        if (failure) {
            std::rethrow_exception(failure);
        }
    }
    virtual void require_consistent(std::uint64_t) const {}
    // Outgoing and incoming buffers are indexed by communicator rank.
    // Exchange is collective, including ranks with no messages.
    using RankBuffers = std::vector<std::vector<Complex>>;
    virtual RankBuffers exchange(const RankBuffers& outgoing) const;
    virtual void sum(std::vector<int>&) const {
        if (size() != 1) {
            throw std::logic_error("integer sum is unavailable");
        }
    }
    virtual void broadcast_from_leader(std::vector<int>&) const {
        if (size() != 1) {
            throw std::logic_error("integer broadcast is unavailable");
        }
    }
    virtual void sum(std::vector<Complex>&) const {}
    virtual void broadcast_from_leader(std::vector<Complex>&) const {}
};

class SerialCommunicator final : public Communicator {
public:
    int rank() const noexcept override { return 0; }
    int size() const noexcept override { return 1; }
};

// The topology and direct matrix views, executor and communicator must outlive
// this object. Do not mutate those views or call Solve concurrently. All ranks
// construct and solve in the same order. The input RHS view is ignored.
class PreparedSolver {
public:
    PreparedSolver(const ElementProblem&, const Options&, const Executor&, const Communicator&);
    ~PreparedSolver();
    Result Solve(View<Complex> rhs);

private:
    struct Impl;
    std::unique_ptr<Impl> impl;
};

Result solve(const ElementProblem& problem, const Options& options,
             const Executor& executor, const Communicator& communicator);

} // namespace radia::hddm
