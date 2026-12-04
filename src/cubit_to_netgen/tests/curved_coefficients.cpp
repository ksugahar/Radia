#include <meshing.hpp>
#include <sstream>

using namespace netgen;

class TestEdge : public GeometryEdge
{
public:
  using GeometryEdge::GeometryEdge;
  double GetLength() const override { return 1; }
  Point<3> GetCenter() const override { return GetPoint(0.5); }
  Point<3> GetPoint(double t) const override { return Point<3>(t, t*t, 0); }
  double CalcStep(double, double) const override { return 1; }
  void ProjectPoint(Point<3> & p, EdgePointGeomInfo * info) const override
  {
    info->dist = p(0);
    p = GetPoint(info->dist);
  }
  Vec<3> GetTangent(double t) const override { return Vec<3>(1, 2*t, 0); }
};

class TestGeometry : public NetgenGeometry
{
public:
  TestGeometry()
  {
    edges.Append(std::make_unique<TestEdge>(start, end));
  }

private:
  struct Vertex : GeometryVertex
  {
    Point<3> GetPoint() const override { return Point<3>(0, 0, 0); }
  };
  Vertex start, end;
};

void TestEdgeTangent()
{
  TestGeometry geometry;
  EdgePointGeomInfo info;
  info.dist = 0.75;
  const auto tangent = geometry.GetTangent(Point<3>(0.25, 0, 0), 9, 10, info, 1);
  if (tangent(0) != 1 || tangent(1) != 0.5 || tangent(2) != 0)
    throw Exception("Tangent did not use the projected parameter of the geometry edge");
}


int main ()
{
  TestEdgeTangent();
  // Single triangle of order three with one face and one edge mode.
  // Each storage offset row includes its terminal offset.
  std::istringstream input(R"(mesh3d
dimension
3
surfaceelements
1
1 1 1 0 3 1 2 3
points
3
0 0 0
1 0 0
0 1 0
curvedelements
3 3 1 1
1 3
4 0 2 2 2
2 0 1
2 0 0 0 0 0 0
1 0 0 0
0
3 f t
endmesh
)");
  Mesh mesh;
  mesh.Load(input);
  auto & curved = mesh.GetCurvedElements();
  const auto surface = SurfaceElementIndex::FromNr0(0);
  const Point<2> interior(0.2, 0.3);
  const Point<2> vertex(1, 0);
  Point<3> original, edge_curved, face_curved, fixed_vertex, moved_vertex;
  curved.CalcSurfaceTransformation(interior, surface, original);
  curved.CalcSurfaceTransformation(vertex, surface, fixed_vertex);

  auto edge = curved.GetEdgeCoefficients(EdgeIndex::FromNr0(0));
  auto empty = curved.GetEdgeCoefficients(EdgeIndex::FromNr0(1));
  auto face = curved.GetFaceCoefficients(FaceIndex::FromNr0(0));
  if (edge.Size() != 2 || empty.Size() != 0 || face.Size() != 1)
    throw Exception("Unexpected curved coefficient span size");
  edge[0](2) = 0.1;
  curved.CalcSurfaceTransformation(interior, surface, edge_curved);
  face[0](2) = 0.2;
  curved.CalcSurfaceTransformation(interior, surface, face_curved);
  curved.CalcSurfaceTransformation(vertex, surface, moved_vertex);
  if (fabs(edge_curved(2)-original(2)) < 1e-6 ||
      fabs(face_curved(2)-edge_curved(2)) < 1e-6 ||
      fabs(moved_vertex(2)-fixed_vertex(2)) > 1e-12)
    throw Exception("Coefficient edits did not move the interior and preserve the vertex");

  try
    {
      curved.GetFaceCoefficients(FaceIndex::FromNr0(1));
    }
  catch (const Exception &)
    {
      return 0;
    }
  throw Exception("Out-of-range face index was accepted");
}
