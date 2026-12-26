#ifndef RADIA_AMG_PYTHON_MODULE
#define RADIA_AMG_PYTHON_MODULE _gpu_resident_amg
#endif
// SPDX-License-Identifier: Apache-2.0
#include "resident_amg_host.hpp"
#include <algorithm>
#include <climits>
#include <cmath>
#include "rad_nanobind_array.h"
#include <stdexcept>
namespace nb = nanobind;
namespace radia_gpu_resident_amg_python {
template <class T> std::vector<T> array(const radia::ConstNumpyArray<T>& a) {
  if (a.ndim() != 1)
    throw std::invalid_argument("contiguous typed vector required");
  return {a.data(), a.data() + a.size()};
}
template <class T> std::vector<T> array(nb::handle o) {
  radia::ConstNumpyArray<T> a;
  // No conversion: a cast would wrap 64-bit or truncate float indices.
  if (!nb::try_cast(o, a, false))
    throw std::invalid_argument(
        "contiguous typed vector of the exact dtype required");
  return array(a);
}
AmgCSR csr(nb::dict d) {
  AmgCSR a;
  a.n = nb::cast<int>(d["n"]);
  a.m = nb::cast<int>(d["m"]);
  a.row = array<int>(d["row"]);
  a.col = array<int>(d["col"]);
  a.val = array<double>(d["val"]);
  if (a.n < 1 || a.m < 1 || a.n > INT_MAX / 8 - 256 ||
      a.m > INT_MAX / 8 - 256 || a.row.size() != size_t(a.n) + 1 ||
      a.col.size() != a.val.size() || a.val.size() > 2147483647 ||
      a.row.front() != 0 || a.row.back() != a.val.size())
    throw std::invalid_argument("CSR dimensions");
  for (int i = 0; i < a.n; ++i) {
    if (a.row[i] < 0 || a.row[i + 1] < a.row[i] ||
        size_t(a.row[i + 1]) > a.val.size())
      throw std::invalid_argument("CSR rows");
    int last = -1;
    for (int j = a.row[i]; j < a.row[i + 1]; ++j) {
      if (a.col[j] <= last || a.col[j] >= a.m || !std::isfinite(a.val[j]))
        throw std::invalid_argument("CSR entries");
      last = a.col[j];
    }
  }
  return a;
}
struct Resident {
  void *p = nullptr;
  int n;
  Resident(nb::list input, radia::ConstNumpyArray<double> inverse) {
    std::vector<AmgLevel> levels;
    for (auto item : input) {
      auto d = nb::cast<nb::dict>(item);
      AmgLevel l;
      l.a = csr(nb::cast<nb::dict>(d["a"]));
      if (l.a.n != l.a.m)
        throw std::invalid_argument("square level required");
      l.smoother = array<double>(d["smoother"]);
      if (l.smoother.size() != size_t(l.a.n))
        throw std::invalid_argument("smoother dimension");
      for (auto v : l.smoother)
        if (!std::isfinite(v) || v <= 0)
          throw std::invalid_argument("positive finite smoother");
      if (d.contains("p")) {
        l.p = csr(nb::cast<nb::dict>(d["p"]));
        l.r = csr(nb::cast<nb::dict>(d["r"]));
      }
      levels.push_back(std::move(l));
    }
    if (levels.empty() || levels.size() > 30)
      throw std::invalid_argument("hierarchy depth");
    n = levels.front().a.n;
    for (size_t i = 0; i + 1 < levels.size(); ++i)
      if (levels[i].p.n != levels[i].a.n ||
          levels[i].p.m != levels[i + 1].a.n ||
          levels[i].r.n != levels[i + 1].a.n || levels[i].r.m != levels[i].a.n)
        throw std::invalid_argument("transfer dimensions");
    int c = levels.back().a.n;
    if (c > 128 || inverse.size() != size_t(c) * c)
      throw std::invalid_argument("coarse inverse dimension");
    auto v = array<double>(inverse);
    for (auto q : v)
      if (!std::isfinite(q))
        throw std::invalid_argument("coarse nonfinite");
    p = amg_create(levels, v);
  }
  Resident(const Resident &) = delete;
  Resident &operator=(const Resident &) = delete;
  ~Resident() {
    if (p)
      amg_release(p);
  }
  void close() {
    if (p) {
      amg_release(p);
      p = nullptr;
    }
  }
  nb::tuple solve(radia::ConstNumpyArray<double> b, double tol,
                  int limit) {
    if (!p)
      throw std::runtime_error("released AMG context");
    if (b.ndim() != 1 || b.size() != n || !std::isfinite(tol) || tol <= 0 ||
        tol > 1e-6 || limit < 1 || limit > 100000)
      throw std::invalid_argument("solve inputs");
    for (auto v : array<double>(b))
      if (!std::isfinite(v))
        throw std::invalid_argument("RHS nonfinite");
    auto x = radia::NumpyOutput<double>({n});
    AmgStats s;
    s = amg_solve(p, b.data(), x.data(), tol, limit);
    nb::dict info;
    info["backend"] = "gpu";
    info["preconditioner"] = "smoothed-aggregation AMG V-cycle";
    info["iterations"] = s.iterations;
    info["true_relative_residual"] = s.residual;
    info["certificate_gate"] = s.certificate_gate;
    info["owned_device_bytes"] = s.bytes;
    info["solve_count"] = s.solves;
    info["residual_refinements"] = s.residual_refinements;
    info["initial_original_residual"] = s.initial_original_residual;
    info["transfer_included"] = true;
    info["graph_batch_iterations"] = 8;
    info["iteration_host_syncs"] = s.graph_batches;
    info["matrix_and_work_vectors_resident"] = true;
    return nb::make_tuple(x, info);
  }
};
}  // namespace radia_gpu_resident_amg_python
NB_MODULE(RADIA_AMG_PYTHON_MODULE, m) {
  using Resident = radia_gpu_resident_amg_python::Resident;
  nb::class_<Resident>(m, "Resident")
      .def(nb::init<nb::list, radia::ConstNumpyArray<double>>(),
           nb::arg("levels"), nb::arg("coarse_inverse").noconvert())
      .def("solve", &Resident::solve, nb::arg("rhs").noconvert(),
           nb::arg("tolerance") = 1e-12, nb::arg("max_iterations") = 10000)
      .def("close", &Resident::close);
}
