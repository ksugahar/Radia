#include "periodic_copy.hpp"
#include "../netgen_meshing.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>
namespace netgen_curving
{

using netgen::Exception;

namespace {

// The face basis is Netgen's curved triangle bubble times two Jacobi
// polynomials. Keep the x-major coefficient order used by curvedelems.cpp.
std::vector<double> scaled_jacobi(int degree, double x, double scale, int alpha)
{
  constexpr double beta = 2;
  std::vector<double> values(degree + 1, 1.0);
  for (int index = 0; index < degree; ++index)
    {
      const double sum = 2 * index + alpha + beta;
      const double denominator = 2 * (index + 1) * (index + alpha + beta + 1) * sum;
      const double a = (sum + 1) * (alpha * alpha - beta * beta) / denominator;
      const double b = sum * (sum + 1) * (sum + 2) / denominator;
      const double c = 2 * (index + alpha) * (index + beta) * (sum + 2) / denominator;
      values[index + 1] = (a * scale + b * x) * values[index];
      if (index > 0)
        values[index + 1] -= c * scale * scale * values[index - 1];
    }
  return values;
}

void triangle_shapes(int order, double x, double y, double *values)
{
  const int degree = order - 3;
  const double bubble = (1 + x - y) * y * (1 - x - y);
  const auto horizontal = scaled_jacobi(degree, x, 1 - y, 2);
  for (int ix = 0; ix <= degree; ++ix)
    {
      const auto vertical = scaled_jacobi(degree - ix, 2 * y - 1, 1, 2 * ix + 5);
      for (int iy = 0; iy <= degree - ix; ++iy)
        *values++ = (horizontal[ix] * bubble) * vertical[iy];
    }
}

using netgen::Array;

static void gauss_rule (int n, Array<double> & xi, Array<double> & wi)
  {
    xi.SetSize (n);
    wi.SetSize (n);

    int m = (n+1)/2;
    double p1, p2, p3;
    double pp, z, z1;
    for (int i = 1; i <= m; i++)
      {
        z = std::cos ( std::acos(-1.0) * (i - 0.25) / (n + 0.5));
        while(1)
          {
            p1 = 1; p2 = 0;
            for (int j = 1; j <= n; j++)
              {
                p3 = p2; p2 = p1;
                p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j;
              }
            // p1 is legendre polynomial

            pp = n * (z*p1-p2) / (z*z - 1);
            z1 = z;
            z = z1-p1/pp;

            if (std::abs (z - z1) < 1e-14) break;
          }

        xi[i-1] = 0.5 * (1 - z);
        xi[n-i] = 0.5 * (1 + z);
        wi[i-1] = wi[n-i] = 1.0 / ( (1  - z * z) * pp * pp);
      }
  }

  // Return the change of coefficients from master to slave triangle ordering.
  std::vector<double> triangle_face_permutation(int order, const std::array<int, 3>& slave_to_master)
  {
    const int degree = order - 3;
    const int count = (degree + 1) * (degree + 2) / 2;
    std::vector<double> transform(size_t(count) * count, 0.0);
    netgen::Array<double> points, weights;
    gauss_rule(order + 1, points, weights);
    netgen::Array<double> master(count), slave(count);
    std::vector<std::vector<int>> degrees(degree + 1);
    int index = 0;
    for (int i = 0; i <= degree; i++)
      for (int j = 0; j <= degree - i; j++)
        degrees[i + j].push_back(index++);

    // The triangle Jacobi modes are L2-orthogonal including the face bubble.
    // A permutation preserves area and total degree, so only equal-degree
    // blocks can couple. The Duffy rule integrates products of degree 2*order.
    netgen::Array<double> norm(count);
    norm = 0.0;
    for (auto i : points.Range())
      for (auto j : points.Range())
        {
          const double z = points[i], x = (1 - z) * points[j];
          const std::array<double, 3> ls{x, 1 - z - x, z};
          std::array<double, 3> lm;
          for (int k = 0; k < 3; k++)
            lm[slave_to_master[k]] = ls[k];
          triangle_shapes(order, ls[1] - ls[0], ls[2], &slave[0]);
          triangle_shapes(order, lm[1] - lm[0], lm[2], &master[0]);
          const double weight = weights[i] * weights[j] * (1 - z);
          for (const auto& block : degrees)
            for (int row : block)
              {
                const double factor = weight * slave[row];
                norm[row] += factor * slave[row];
                for (int column : block)
                  transform[size_t(row) * count + column] += factor * master[column];
              }
        }
    for (const auto& block : degrees)
      for (int row : block)
        {
          if (!std::isfinite(norm[row]) || norm[row] <= 0)
            throw Exception("CopyPeriodicCoefficients: invalid triangle mode norm");
          for (int column : block)
            transform[size_t(row) * count + column] /= norm[row];
        }
    return transform;
  }

} // namespace
std::vector<PeriodicTransfer> copy_periodic_coefficients (
  netgen::Mesh& mesh,
  const std::vector<std::array<int, 3>>& master_tris,
  const std::vector<std::array<int, 3>>& slave_tris)
{
  auto& curved = mesh.GetCurvedElements();
  if (master_tris.size() != slave_tris.size())
    throw Exception("CopyPeriodicCoefficients: master/slave triangle count mismatch");
  const int order = curved.GetOrder();
  if (order < 1)
    throw Exception("CopyPeriodicCoefficients: invalid polynomial order");
  if (curved.IsRational())
    throw Exception("CopyPeriodicCoefficients: rational geometry is unsupported");
  std::vector<PeriodicTransfer> plan;

  const auto& top = mesh.GetTopology();
  const size_t nedges = top.GetNEdges(), nfaces = top.GetNFaces();
  std::map<std::array<int, 2>, int> edges;
  std::map<std::array<int, 3>, int> faces;
  for (size_t e = 0; e < nedges; e++)
    {
      auto v = top.GetEdgeVertices(netgen::IndexBASE<netgen::EdgeIndex>() + e);
      std::array<int, 2> key{v[0].Nr1(), v[1].Nr1()};
      if (key[0] >= key[1] || !edges.emplace(key, int(e)).second)
        throw Exception("CopyPeriodicCoefficients: noncanonical or duplicate topology edge");
    }
  for (size_t f = 0; f < nfaces; f++)
    {
      auto v = top.GetFaceVertices(netgen::IndexBASE<netgen::FaceIndex>() + f);
      if (v.Size() != 3)
        continue;
      std::array<int, 3> key{v[0].Nr1(), v[1].Nr1(), v[2].Nr1()};
      std::sort(key.begin(), key.end());
      if (!faces.emplace(key, int(f)).second)
        throw Exception("CopyPeriodicCoefficients: duplicate topology face");
    }
  auto lookup = [] (auto& table, auto key, const char* kind) {
    auto found = table.find(key);
    if (found == table.end())
      throw Exception(std::string("CopyPeriodicCoefficients: missing ") + kind);
    return found->second;
  };

  struct Owner
  {
    int master, sign;
    std::array<int, 3> permutation{0, 1, 2};
  };
  std::map<int, Owner> edge_owners, face_owners;
  auto own = [] (auto& owners, int slave, Owner owner) {
    auto ins = owners.emplace(slave, owner);
    if (!ins.second && (ins.first->second.master != owner.master || ins.first->second.sign != owner.sign || ins.first->second.permutation != owner.permutation))
      throw Exception("CopyPeriodicCoefficients: conflicting seam coefficient ownership");
  };
  for (size_t t = 0; t < master_tris.size(); t++)
    {
      auto m = master_tris[t], sl = slave_tris[t];
      auto ms = m, ss = sl;
      std::sort(ms.begin(), ms.end());
      std::sort(ss.begin(), ss.end());
      std::array<int, 3> permutation;
      for (int k = 0; k < 3; ++k)
        {
          const auto image = std::find(sl.begin(), sl.end(), ss[k]);
          const int original = m[image - sl.begin()];
          permutation[k] = int(std::find(ms.begin(), ms.end(), original) - ms.begin());
        }
      own(face_owners, lookup(faces, ss, "triangular face"), {lookup(faces, ms, "triangular face"), 1, permutation});
      for (int a = 0; a < 3; a++)
        for (int b = a + 1; b < 3; b++)
          {
            std::array<int, 2> me{m[a], m[b]}, te{sl[a], sl[b]};
            const int sign = te[0] < te[1] ? 1 : -1;
            std::sort(me.begin(), me.end());
            std::sort(te.begin(), te.end());
            // the master edge keeps its own canonical direction; the image
            // direction is compared against the master's increasing order
            const int msign = m[a] < m[b] ? 1 : -1;
            own(edge_owners, lookup(edges, te, "edge"), {lookup(edges, me, "edge"), sign * msign});
          }
    }

  if (!curved.IsHighOrder())
    return plan;
  std::map<std::pair<int, std::array<int, 3>>, std::vector<double>> face_transforms;
  const std::array<int, 3> identity{0, 1, 2};

  auto coeffs = [&] (bool face, int entity) {
    return face ? curved.GetFaceCoefficients(netgen::FaceIndex::FromNr0(entity))
                : curved.GetEdgeCoefficients(netgen::EdgeIndex::FromNr0(entity));
  };
  auto stage = [&] (bool face, auto& owners) {
    std::set<int> sources;
    for (auto& row : owners)
      sources.insert(row.second.master);
    for (auto& row : owners)
      {
        const int slave = row.first, master = row.second.master;
        if (sources.count(slave))
          throw Exception("CopyPeriodicCoefficients: coefficient source and destination overlap");
        auto src = coeffs(face, master);
        auto dst = coeffs(face, slave);
        const int count = src.Size();
        if (dst.Size() != src.Size() || count > (face ? (order - 1) * (order - 2) / 2 : order - 1))
          throw Exception("CopyPeriodicCoefficients: coefficient layout mismatch");
        const std::vector<double>* transform = nullptr;
        if (face && count > 1 && row.second.permutation != identity)
          {
            int face_order = 3;
            while ((face_order - 1) * (face_order - 2) / 2 < count)
              ++face_order;
            if ((face_order - 1) * (face_order - 2) / 2 != count)
              throw Exception("CopyPeriodicCoefficients: invalid triangle mode count");
            const auto key = std::make_pair(face_order, row.second.permutation);
            auto it = face_transforms.find(key);
            if (it == face_transforms.end())
              it = face_transforms.emplace(key, triangle_face_permutation(face_order, row.second.permutation)).first;
            transform = &it->second;
          }
        for (int mode = 0; mode < count; mode++)
          {
            for (int axis = 0; axis < 3; axis++)
              if (!std::isfinite(src[mode](axis)) || !std::isfinite(dst[mode](axis)))
                throw Exception("CopyPeriodicCoefficients: nonfinite coefficient");
            const int sign = (!face && mode % 2 == 1) ? row.second.sign : 1;
            std::array<double, 3> expected{sign * src[mode](0), sign * src[mode](1), sign * src[mode](2)};
            if (transform)
              {
                expected = {};
                for (int j = 0; j < count; ++j)
                  for (int k = 0; k < 3; ++k)
                    expected[k] += (*transform)[size_t(mode) * count + j] * src[j](k);
                for (double value : expected)
                  if (!std::isfinite(value))
                    throw Exception("CopyPeriodicCoefficients: nonfinite transformed coefficient");
              }
            plan.push_back({face, master, slave, mode, sign, {dst[mode](0), dst[mode](1), dst[mode](2)}, expected});
          }
      }
  };
  stage(false, edge_owners);
  stage(true, face_owners);

  auto put = [&] (const PeriodicTransfer& tr, const std::array<double, 3>& v) {
    netgen::Vec<3>& c = coeffs(tr.face, tr.slave)[tr.mode];
    for (int k = 0; k < 3; k++)
      c(k) = v[k];
  };
  try
    {
      for (auto& tr : plan)
        put(tr, tr.expected);
      for (auto& tr : plan)
        for (int k = 0; k < 3; k++)
          if (coeffs(tr.face, tr.slave)[tr.mode](k) != tr.expected[k])
            throw Exception("CopyPeriodicCoefficients: paired coefficient equality failed");
    }
  catch (...)
    {
      for (auto& tr : plan)
        put(tr, tr.original);
      throw;
    }
  return plan;
}

} // namespace netgen_curving
