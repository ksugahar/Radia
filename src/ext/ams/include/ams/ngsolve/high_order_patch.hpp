/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <comp.hpp>
#include <sparsematrix.hpp>
// The module is built at the SIMD width of the NGSolve wheel. This kernel shares
// no SIMD type with NGSolve, so it alone uses AVX2 on x86-64.
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#define RADIA_PATCH_AVX2
#endif
#if defined(RADIA_PATCH_AVX2) && !defined(_MSC_VER)
#define RADIA_PATCH_TARGET __attribute__((target("avx2")))
#else
#define RADIA_PATCH_TARGET
#endif

#ifdef _MSC_VER
#pragma float_control(precise, on, push)
#endif

namespace radia::high_order_ams {
using namespace ngcomp;
using namespace ngla;
using ngla::Complex;
using ngla::SparseMatrix;

// Exact complex-symmetric LDL transpose with minimum-degree ordering.
struct Column {
  Complex diagonal;
  std::vector<std::pair<int, Complex>> lower;
};

struct Patch {
  std::vector<int> dofs;
  std::vector<int> order;
  std::vector<Column> factors;
  size_t stored = 0;
  double growth = 1;

  RADIA_PATCH_TARGET void Factor(const SparseMatrix<Complex>& matrix) {
    const int n = int(dofs.size());
    double original_max = 0;
    std::vector<Complex> work(size_t(n) * n);
    std::vector<unsigned char> graph(size_t(n) * n);
    std::vector<int> degree(n, 0);
    auto edge = [&](int i, int j) -> unsigned char& {
      return graph[size_t(std::min(i, j)) * n + std::max(i, j)];
    };
    auto connect = [&](int i, int j) {
      if (!edge(i, j)) {
        edge(i, j) = 1;
        ++degree[i];
        ++degree[j];
      }
    };
    for (int i = 0; i < n; ++i) {
      const auto cols = matrix.GetRowIndices(dofs[i]);
      const auto vals = matrix.GetRowValues(dofs[i]);
      int j = 0;
      for (size_t k = 0; k < cols.Size() && j < n; ++k) {
        while (j < n && dofs[j] < cols[k])
          ++j;
        if (j == n || dofs[j] != cols[k])
          continue;
        const Complex value = vals(k);
        work[size_t(i) * n + j] = value;
        if (!(std::abs(value.real()) + std::abs(value.imag()) <= original_max)) {
          const double magnitude = std::abs(value);
          if (!std::isfinite(magnitude))
            throw std::runtime_error("Nonfinite entry in patch matrix");
          original_max = std::max(original_max, magnitude);
        }
        if (i != j)
          connect(i, j);
      }
    }
    double growth_max = original_max;
    const double growth_limit = 2 * (1 + 8.0 * n * std::numeric_limits<double>::epsilon());
    std::vector<bool> eliminated(n, false);
    order.reserve(n);
    factors.reserve(n);
    std::vector<Complex> pivot_entries;
    for (int step = 0; step < n; ++step) {
      int pivot = -1;
      for (int i = 0; i < n; ++i)
        if (!eliminated[i] && (pivot < 0 || degree[i] < degree[pivot]))
          pivot = i;
      const Complex diagonal = work[size_t(pivot) * n + pivot];
      const double pivot_magnitude = std::abs(diagonal);
      if (!std::isfinite(pivot_magnitude) || pivot_magnitude == 0)
        throw std::runtime_error("Invalid pivot in exact sparse patch LDLT");
      eliminated[pivot] = true;
      order.push_back(pivot);
      auto& column = factors.emplace_back();
      column.diagonal = diagonal;
      column.lower.reserve(degree[pivot]);
      pivot_entries.clear();
      for (int i = 0; i < n; ++i) {
        const auto state = edge(pivot, i);
        if (eliminated[i] || !state)
          continue;
        // State 1 retains the caller's original entry on either side.
        // State 2 uses the symmetric update stored in the upper triangle.
        const Complex entry = state == 2 && i > pivot
          ? work[size_t(pivot) * n + i] : work[size_t(i) * n + pivot];
        pivot_entries.push_back(entry);
        column.lower.emplace_back(i, entry / diagonal);
      }
      for (size_t row = 0; row < column.lower.size(); ++row) {
        const auto [i, multiplier] = column.lower[row];
        --degree[i];
        auto* work_row = work.data() + size_t(i) * n;
        auto* graph_row = graph.data() + size_t(i) * n;
        auto record = [&](int j, Complex value) {
          work_row[j] = value;
          if (i != j && graph_row[j] != 2) {
            if (!graph_row[j]) {
              ++degree[i];
              ++degree[j];
            }
            graph_row[j] = 2;
          }
          if (!(std::abs(value.real()) + std::abs(value.imag()) <= growth_max)) {
            const double magnitude = std::abs(value);
            if (!(magnitude / original_max <= growth_limit))
              throw std::runtime_error("Patch LDLT exceeded the sectorial element growth bound");
            growth_max = std::max(growth_max, magnitude);
          }
        };
        size_t col = row;
#if defined(RADIA_PATCH_AVX2)
        const auto real_multiplier = _mm256_set1_pd(multiplier.real());
        const auto imag_multiplier = _mm256_set1_pd(multiplier.imag());
#endif
        while (col < column.lower.size()) {
          const int j = column.lower[col].first;
#if defined(RADIA_PATCH_AVX2)
          if (col + 1 < column.lower.size() && column.lower[col + 1].first == j + 1) {
            const auto entries = _mm256_loadu_pd(reinterpret_cast<const double*>(work_row + j));
            const auto pivots = _mm256_loadu_pd(reinterpret_cast<const double*>(pivot_entries.data() + col));
            const auto real_products = _mm256_mul_pd(real_multiplier, pivots);
            const auto imag_products = _mm256_mul_pd(imag_multiplier, _mm256_permute_pd(pivots, 5));
            const auto values = _mm256_sub_pd(entries, _mm256_addsub_pd(real_products, imag_products));
            // Two already-filled entries need no structural updates. An
            // ordered comparison sends NaNs and large entries to the guard.
            const auto components_abs = _mm256_andnot_pd(_mm256_set1_pd(-0.0), values);
            const auto bounds = _mm256_add_pd(components_abs, _mm256_permute_pd(components_abs, 5));
            if (graph_row[j] == 2 && graph_row[j + 1] == 2 &&
                _mm256_movemask_pd(_mm256_cmp_pd(bounds, _mm256_set1_pd(growth_max), _CMP_LE_OQ)) == 15) {
              _mm256_storeu_pd(reinterpret_cast<double*>(work_row + j), values);
            } else {
              alignas(32) double components[4];
              _mm256_store_pd(components, values);
              record(j, Complex(components[0], components[1]));
              record(j + 1, Complex(components[2], components[3]));
            }
            col += 2;
            continue;
          }
#endif
          const Complex entry = work_row[j];
          const Complex pivot_entry = pivot_entries[col];
          const double real = entry.real() -
            (multiplier.real() * pivot_entry.real() - multiplier.imag() * pivot_entry.imag());
          const double imag = entry.imag() -
            (multiplier.real() * pivot_entry.imag() + multiplier.imag() * pivot_entry.real());
          record(j, Complex(real, imag));
          ++col;
        }
      }
      stored += 1 + column.lower.size();
    }
    if (original_max > 0)
      growth = growth_max / original_max;
  }

  void SolveLocal(std::vector<Complex>& rhs) const {
    for (size_t k = 0; k < order.size(); ++k) {
      for (const auto& [j, value] : factors[k].lower)
        rhs[j] -= value * rhs[order[k]];
    }
    for (size_t k = order.size(); k-- > 0;) {
      auto& result = rhs[order[k]];
      result /= factors[k].diagonal;
      for (const auto& [j, value] : factors[k].lower)
        result -= value * rhs[j];
    }
  }

  void Apply(const SparseMatrix<Complex>& matrix, FlatVector<Complex> x,
             FlatVector<Complex> b, std::vector<Complex>& rhs) const {
    rhs.resize(dofs.size());
    for (size_t i = 0; i < dofs.size(); ++i) {
      const int d = dofs[i];
      auto cols = matrix.GetRowIndices(d);
      auto vals = matrix.GetRowValues(d);
      Complex residual = b(d);
      for (size_t j = 0; j < cols.Size(); ++j)
        residual -= vals(j) * x(cols[j]);
      rhs[i] = residual;
    }
    SolveLocal(rhs);
    for (size_t i = 0; i < dofs.size(); ++i)
      x(dofs[i]) += rhs[i];
  }
};

class SparsePatches {
  using FESpace = ngcomp::FESpace;
  const SparseMatrix<Complex>& matrix;
  std::vector<Patch> patches;
  std::vector<std::vector<int>> colors;

public:
  SparsePatches(const SparseMatrix<Complex>& a, const FESpace& space, bool condensed)
      : matrix(a) {
    if (a.IsSymmetricStorage())
      throw std::invalid_argument("Expected full complex symmetric matrix storage");
    const auto mesh = space.GetMeshAccess();
    const auto free = space.GetFreeDofs(condensed);
    patches.resize(mesh->GetNV());
    Array<DofId> dofs;
    auto add = [&](NodeId node, auto vertices) {
      space.GetDofNrs(node, dofs);
      for (auto vertex : vertices)
        for (int dof : dofs)
          if (dof >= 0 && free->Test(dof))
            patches[vertex].dofs.push_back(dof);
    };
    for (size_t i = 0; i < mesh->GetNEdges(); ++i)
      add(NodeId(NT_EDGE, i), mesh->GetEdgePNums(i));
    for (size_t i = 0; i < mesh->GetNFaces(); ++i)
      add(NodeId(NT_FACE, i), mesh->GetFacePNums(i));
    if (!condensed)
      for (size_t i = 0; i < mesh->GetNE(VOL); ++i)
        add(NodeId(NT_CELL, i), mesh->GetElVertices(ElementId(VOL, i)));
    for (auto& patch : patches) {
      auto& indices = patch.dofs;
      std::sort(indices.begin(), indices.end());
      indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
    }
    std::vector<std::exception_ptr> failures(patches.size());
    SharedLoop2 jobs(patches.size());
    ParallelJob([&](const TaskInfo&) {
      for (int i : jobs) {
        try {
          patches[i].Factor(matrix);
        } catch (...) {
          failures[i] = std::current_exception();
        }
      }
    });
    for (const auto& failure : failures)
      if (failure)
        std::rethrow_exception(failure);

    // Color by the same adjacency and order as the dense baseline.
    std::vector<uint32_t> mask(matrix.Width());
    std::vector<bool> assigned(patches.size(), false);
    size_t remaining = patches.size();
    for (size_t base = 0; remaining; base += 32) {
      std::fill(mask.begin(), mask.end(), 0);
      for (size_t i = 0; i < patches.size(); ++i) {
        if (assigned[i])
          continue;
        const auto& indices = patches[i].dofs;
        uint32_t used = 0;
        for (int dof : indices)
          used |= mask[dof];
        if (used == UINT32_MAX)
          continue;
        assigned[i] = true;
        --remaining;
        if (indices.empty())
          continue;
        unsigned color = 0;
        while (used & (uint32_t(1) << color))
          ++color;
        if (colors.size() <= base + color)
          colors.resize(base + color + 1);
        colors[base + color].push_back(int(i));
        for (int dof : indices)
          for (auto neighbor : matrix.GetRowIndices(dof))
            mask[neighbor] |= uint32_t(1) << color;
      }
    }
  }

  void Sweep(BaseVector& solution, const BaseVector& rhs, bool backwards) const {
    auto x = solution.FV<Complex>();
    auto b = rhs.FV<Complex>();
    for (size_t step = 0; step < colors.size(); ++step) {
      const auto& color = colors[backwards ? colors.size() - step - 1 : step];
      std::vector<std::exception_ptr> failures(color.size());
      SharedLoop2 jobs(color.size());
      ParallelJob([&](const TaskInfo&) {
        std::vector<Complex> local_rhs;
        for (int i : jobs) {
          try {
            patches[color[i]].Apply(matrix, x, b, local_rhs);
          } catch (...) {
            failures[i] = std::current_exception();
          }
        }
      });
      for (const auto& failure : failures)
        if (failure)
          std::rethrow_exception(failure);
    }
  }

  const auto& Patches() const { return patches; }
};
} // namespace radia::high_order_ams

#ifdef _MSC_VER
#pragma float_control(pop)
#endif
