#pragma once

#include "face_factor.hpp"
#include "interior_factor.hpp"
#include "topology.hpp"

#include <memory>
#include <set>

namespace radia::hddm::detail {

struct Face {
    int neighbor;
    int begin;
    int size;
    Vector weight;
};

struct Subdomain {
    std::vector<int> interior;
    std::vector<int> boundary;
    std::vector<Face> faces;
    std::vector<std::size_t> coupling_offsets;
    std::vector<std::int32_t> coupling_rows;
    Vector coupling_values;
    std::unique_ptr<InteriorFactor> factor;
    std::unique_ptr<FaceElimination> face_factor;
    Vector schur;
    std::vector<std::size_t> boundary_offsets;
    std::vector<std::int32_t> boundary_columns;
    Vector boundary_values;
    int face_size = 0;

    void condense(const Vector& full_rhs, Vector& interior_rhs, Vector& contribution) const;
    void expand(const Vector& full_rhs, Vector& solution, Vector& rhs) const;
    void apply(const Vector& input, Vector& contribution, Vector& interior_rhs) const;
};

Subdomain describe_subdomain(const Topology& topology, int part);

struct AssemblyScratch {
    struct Entry { int column, row; Complex value; };
    std::vector<Entry> entries;
    std::vector<std::size_t> adjacency_offsets;
    std::vector<int> adjacency;
    std::vector<int> indices, inverse;
    std::vector<std::size_t> cursor;
    SparseColumns columns;
    Vector frontal_panel;
    std::vector<std::vector<int>> ordering_rows;
    std::vector<int> ordering_merge, order, ordering_degree;
    std::vector<std::uint64_t> ordering_bits;
    std::set<std::pair<int, int>> ordering_queue;
};

Subdomain assemble_subdomain(const ElementProblem& problem,
                             const std::vector<std::size_t>& matrix_offsets,
                             const std::vector<int>& elements,
                             const Topology& topology, int part, AssemblyScratch& scratch,
                             std::array<double, 4>& timings);

} // namespace radia::hddm::detail
