#include "netgen_curving/periodic_copy.hpp"
#include <meshing.hpp>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <limits>
#include <sstream>

using namespace netgen;

namespace
{
std::unique_ptr<Mesh> MakeSeam (int order, const std::array<int, 3>& permutation, bool quad = false, bool rational = false)
{
  const int vertices = quad ? 4 : 3;
  const int edges = 2 * vertices;
  const int modes = quad ? 0 : (order - 1) * (order - 2) / 2;
  const std::array<std::array<int, 2>, 4> base{{{0, 0}, {1, 0}, {0, 1}, {-1, 1}}};
  std::stringstream stream;
  stream << "mesh3d\ndimension\n3\nsurfaceelements\n2\n";
  for (int i = 0; i < 2; ++i)
    {
      stream << i + 1 << ' ' << i + 1 << " 1 0 " << vertices;
      for (int j = 0; j < vertices; ++j)
        stream << ' ' << i * vertices + j + 1;
      stream << '\n';
    }
  stream << "points\n"
         << 2 * vertices << '\n';
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < vertices; ++j)
      {
        const auto point = base[i && j < 3 ? permutation[j] : j];
        stream << point[0] << ' ' << point[1] << ' ' << i << '\n';
      }
  stream << "curvedelements\n"
         << edges;
  for (int i = 0; i < edges; ++i)
    stream << ' ' << order;
  stream << "\n2 " << (quad ? 1 : order) << ' ' << (quad ? 1 : order) << '\n';
  stream << edges + 1;
  for (int i = 0; i <= edges; ++i)
    stream << ' ' << i * (order - 1);
  stream << "\n3 0 " << modes << ' ' << 2 * modes << '\n';
  for (int n : {edges * (order - 1), 2 * modes})
    {
      stream << n << '\n';
      for (int i = 0; i < n; ++i)
        stream << "0 0 0\n";
    }
  stream << "0\n"
         << order << (rational ? " t t\n" : " f t\n") << "endmesh\n";
  auto mesh = std::make_unique<Mesh>();
  mesh->Load(stream);
  return mesh;
}
void check_permutations()
{
  for (int order : {4, 5, 10})
    {
      double worst = 0;
      std::array<int, 3> permutation{0, 1, 2};
      do
        {
          auto mesh = MakeSeam(order, permutation);
          auto& curved = mesh->GetCurvedElements();
          auto& topology = mesh->GetTopology();
          for (int e = 0; e < topology.GetNEdges(); ++e)
            {
              const auto edge = EdgeIndex::FromNr0(e);
              const auto vertices = topology.GetEdgeVertices(edge);
              if (vertices[0].Nr1() > 3)
                continue;
              auto coefficients = curved.GetEdgeCoefficients(edge);
              for (size_t i = 0; i < coefficients.Size(); ++i)
                coefficients[i](2) = 0.03 * (e + 1) / (i + 1);
            }
          auto face = curved.GetFaceCoefficients(topology.GetFace(SurfaceElementIndex::FromNr0(0)));
          for (size_t i = 0; i < face.Size(); ++i)
            {
              face[i](0) = 0.005 / (i + 1);
              face[i](1) = 0.007 / (i + 2);
              face[i](2) = 0.011 / (i + 3);
            }
          std::array<int, 3> mapped;
          for (int j = 0; j < 3; ++j)
            mapped[permutation[j]] = 4 + j;
          const auto transfers = netgen_curving::copy_periodic_coefficients(*mesh, {{1, 2, 3}}, {mapped});
          if (transfers.size() != 3 * (order - 1) + face.Size())
            throw Exception("Wrong number of periodic modes");
          for (const auto& transfer : transfers)
            if (transfer.face)
              std::cout << "coefficient " << order << ' '
                        << permutation[0] << permutation[1] << permutation[2] << ' '
                        << transfer.mode << ' ' << std::setprecision(17)
                        << transfer.expected[0] << ' ' << transfer.expected[1] << ' '
                        << transfer.expected[2] << '\n';
          for (int i = 0; i <= 13; ++i)
            for (int j = 0; j <= 13 - i; ++j)
              {
                const std::array<double, 3> l{double(i) / 13, double(j) / 13, double(13 - i - j) / 13};
                Point<3> master, slave;
                curved.CalcSurfaceTransformation(Point<2>(l[0], l[1]), SurfaceElementIndex::FromNr0(0), master);
                curved.CalcSurfaceTransformation(Point<2>(l[permutation[0]], l[permutation[1]]), SurfaceElementIndex::FromNr0(1), slave);
                const double discrepancy = (slave - master - Vec<3>(0, 0, 1)).Length();
                worst = std::max(worst, discrepancy);
              }
      } while (std::next_permutation(permutation.begin(), permutation.end()));
      std::cout << "Periodic trace order " << order << ", maximum translated deviation " << worst << '\n';
      if (!(worst < 512 * std::numeric_limits<double>::epsilon())) throw Exception("Periodic trace tolerance exceeded");
    }
}

void check_basis()
{
  auto mesh = MakeSeam(5, {0, 1, 2});
  const auto surface = SurfaceElementIndex::FromNr0(0);
  auto& curved = mesh->GetCurvedElements();
  auto face = curved.GetFaceCoefficients(mesh->GetTopology().GetFace(surface));
  constexpr std::array<double, 6> expected{
      0.09375, 0.140625, -0.0234375, 0.0703125, 0.17578125, 0.017578125};
  if (face.Size() != expected.size())
    throw Exception("Unexpected Netgen triangle basis size");
  Point<3> baseline;
  curved.CalcSurfaceTransformation(Point<2>(0.125, 0.375), surface, baseline);
  for (size_t mode = 0; mode < expected.size(); ++mode)
    {
      face[mode](2) = 1;
      Point<3> point;
      curved.CalcSurfaceTransformation(Point<2>(0.125, 0.375), surface, point);
      face[mode](2) = 0;
      if (!(std::abs(point(2) - baseline(2) - expected[mode]) <
            512 * std::numeric_limits<double>::epsilon()))
        throw Exception("Netgen triangle basis changed at mode " + std::to_string(mode)
                        + ": got " + std::to_string(point(2) - baseline(2))
                        + ", expected " + std::to_string(expected[mode]));
    }
}

void check_order_three()
{
  std::istringstream input(R"(mesh3d
dimension
3
surfaceelements
2
1 1 1 0 3 1 2 3
2 2 1 0 3 6 5 4
points
6
0 0 0
1 0 0
0 1 0
0 1 1
1 0 1
0 0 1
curvedelements
6 3 3 3 3 3 3
2 3 3
7 0 2 4 6 8 10 12
3 0 1 2
12
1 2 3 4 5 6
7 8 9 10 11 12
13 14 15 16 17 18
19 20 21 22 23 24
25 26 27 28 29 30
31 32 33 34 35 36
2 1 1 1 0 0 0
0
3 f t
endmesh
)");
  Mesh mesh;
  mesh.Load(input);
  const std::vector<std::array<int, 3>> master{{1, 2, 3}}, slave{{6, 5, 4}};
  auto & curved = mesh.GetCurvedElements();
  auto bad = curved.GetFaceCoefficients(mesh.GetTopology().GetFace(SurfaceElementIndex::FromNr0(1)));
  const double original = bad[0](0);
  bad[0](0) = std::numeric_limits<double>::quiet_NaN();
  bool rejected = false;
  try
    {
      netgen_curving::copy_periodic_coefficients(mesh, master, slave);
    }
  catch (const Exception &)
    {
      rejected = true;
    }
  if (!rejected || !std::isnan(bad[0](0)))
    throw Exception("Nonfinite periodic coefficient was accepted or changed");
  bad[0](0) = original;

  bool overlap_rejected = false;
  try
    {
      netgen_curving::copy_periodic_coefficients(mesh, {master[0], slave[0]},
                                                {slave[0], master[0]});
    }
  catch (const Exception & error)
    {
      overlap_rejected = std::string(error.what()).find("coefficient source and destination overlap")
        != std::string::npos;
    }
  if (!overlap_rejected || bad[0](0) != original)
    throw Exception("Overlapping periodic ownership did not fail before writing");

  auto transfers = netgen_curving::copy_periodic_coefficients(mesh, master, slave);
  if (transfers.size() != 7)
    throw Exception("Expected six edge coefficients and one face coefficient");
  for (const auto & transfer : transfers)
    {
      const int expected_sign = !transfer.face && transfer.mode == 1 ? -1 : 1;
      if (transfer.sign != expected_sign)
        throw Exception("Wrong parity for reversed periodic edge");
      auto source = transfer.face
        ? curved.GetFaceCoefficients(FaceIndex::FromNr0(transfer.master))
        : curved.GetEdgeCoefficients(EdgeIndex::FromNr0(transfer.master));
      auto target = transfer.face
        ? curved.GetFaceCoefficients(FaceIndex::FromNr0(transfer.slave))
        : curved.GetEdgeCoefficients(EdgeIndex::FromNr0(transfer.slave));
      for (int axis = 0; axis < 3; ++axis)
        if (target[transfer.mode](axis) != expected_sign * source[transfer.mode](axis))
          throw Exception("Periodic coefficient differs from its translated source");
    }
}
} // namespace

int main()
{
  check_order_three();
  check_basis();
  check_permutations();
}
