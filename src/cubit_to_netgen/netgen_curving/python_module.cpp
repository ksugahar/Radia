// _netgen_curving: Python access to netgen_curving/ for the regression tests.
// Takes netgen.meshing.Mesh objects; built against the same Netgen SDK (and its
// bundled pybind11) as the netgen package loaded at run time.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "geometric_refit.hpp"
#include "../callbackgeom.hpp"
#include <cmath>

namespace py = pybind11;
namespace nc = netgen_curving;

static auto project_unit_sphere(double x, double y, double z)
{
  const double radius = std::hypot(x, y, z);
  if (!(radius > 0))
    throw std::invalid_argument("Sphere projection is undefined at the origin");
  return std::make_tuple(x/radius, y/radius, z/radius);
}

PYBIND11_MODULE(_netgen_curving, m)
{
  py::module_::import("netgen.meshing");   // registers netgen::Mesh
  m.doc() = "Geometric refitting of curved Netgen meshes";

  m.def("bind_unit_sphere", [](netgen::Mesh & mesh)
  {
    // OCC archives may contain unused edge descriptors. The actual seam
    // segments must all share one descriptor and lie in the meridian plane.
    if (mesh.Regions<2>().Size() != 1 || mesh.SurfaceElements().Size() == 0 ||
        mesh.LineSegments().Size() == 0)
      throw std::invalid_argument("Sphere fixture requires one surface and one meridian seam");
    const auto seam_region = mesh.LineSegments().First().GetIndex();
    if (!mesh.Regions<1>().Range().Contains(seam_region))
      throw std::invalid_argument("Sphere fixture seam descriptor is missing");
    for (const auto & segment : mesh.LineSegments())
      {
        if (segment.GetIndex() != seam_region)
          throw std::invalid_argument("Sphere fixture requires a single seam descriptor");
        for (int endpoint : {0, 1})
          if (!(std::abs(mesh.Point(segment[endpoint])(1)) <= 1e-8))
            throw std::invalid_argument("Sphere fixture seam must lie in the x-z plane");
      }
    for (const auto & face : mesh.SurfaceElements())
      for (int vertex = 0; vertex < face.GetNV(); ++vertex)
        {
          const auto & point = mesh.Point(face[vertex]);
          if (!(std::abs(std::hypot(point(0), point(1), point(2))-1) <= 1e-8))
            throw std::invalid_argument("Sphere fixture boundary must lie on the unit sphere");
        }
    mesh.Regions<2>().First().SetSurfNr(0);
    auto & edge = mesh.Regions<1>()[seam_region];
    edge.SetSurfNr(0, 0);
    edge.SetSurfNr(1, 0);
    auto project = [](int, double x, double y, double z, double, double, bool)
    {
      auto [xp, yp, zp] = project_unit_sphere(x, y, z);
      return std::make_tuple(xp, yp, zp, 0.0, 0.0);
    };
    auto normal = [](int, double x, double y, double z)
    { return project_unit_sphere(x, y, z); };
    auto tangent = [](int, int, int, double x, double, double z)
    { return std::make_tuple(z, 0.0, -x); };
    auto seam = [](int, int, int, double x, double, double z)
    { return project_unit_sphere(x, 0.0, z); };
    mesh.SetGeometry(std::make_shared<netgen::CallbackGeometry>(
        project, normal, 1, tangent, seam));
  }, py::arg("mesh"), "Bind the analytic surface and seam of the sphere repro.");

  m.def("geometric_refit", [](netgen::Mesh & mesh)
        {
          const nc::RefitStats st = nc::geometric_refit(mesh);   // GIL held, as in the fork binding
          py::dict d;
          d["edges_tried"] = st.edges_tried; d["edges_accepted"] = st.edges_accepted;
          d["edges_failed"] = st.edges_failed; d["edges_rejected_distortion"] = st.edges_rejected_distortion;
          d["faces_tried"] = st.faces_tried; d["faces_accepted"] = st.faces_accepted;
          d["faces_failed"] = st.faces_failed; d["faces_rejected_distortion"] = st.faces_rejected_distortion;
          d["edge_dist_before"] = st.edge_dist_before; d["edge_dist_after"] = st.edge_dist_after;
          d["face_dist_before"] = st.face_dist_before; d["face_dist_after"] = st.face_dist_after;
          return d;
        }, py::arg("mesh"),
        "Refit curved-element coefficients of order >= 3 to the mesh geometry; "
        "call after Curve(order). Returns statistics.");

}
