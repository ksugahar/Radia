#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "CubitToNetgen.hpp"
#include "LiveVolMesh.hpp"

namespace py = pybind11;
namespace converter = cubit_to_netgen;

namespace {
converter::Request request(int order, const converter::NamedPeriodicContract *periodic,
                           std::optional<std::array<double, 3>> translation, std::optional<double> match)
{
  converter::Request result{};
  result.order = order;
  if (periodic)
    {
      result.has_periodic = true;
      result.periodic = *periodic;
    }
  if (translation.has_value() != match.has_value())
    throw std::invalid_argument("Kelvin needs both kelvin_translation and kelvin_match");
  result.kelvin_translation = translation;
  result.kelvin_match = match.value_or(0);
  return result;
}
}

PYBIND11_MODULE(cubit_to_netgen, m)
{
  py::module_::import("netgen.meshing");
  py::class_<converter::NamedPeriodicContract>(m, "PeriodicIdentification")
    .def(py::init<>())
    .def_readwrite("name", &converter::NamedPeriodicContract::name)
    .def_readwrite("master_label", &converter::NamedPeriodicContract::master_label)
    .def_readwrite("slave_label", &converter::NamedPeriodicContract::slave_label)
    .def_readwrite("translation", &converter::NamedPeriodicContract::translation)
    .def_readwrite("matching_distance", &converter::NamedPeriodicContract::matching_distance)
    .def_readwrite("boundary_pairs", &converter::NamedPeriodicContract::boundary_pairs);
  m.def("build", [](int order, const converter::NamedPeriodicContract *periodic,
                    std::optional<std::array<double, 3>> translation, std::optional<double> match)
  {
    auto mesh = converter::build(request(order, periodic, translation, match));
    if (!mesh) throw std::runtime_error("Cubit mesh conversion failed");
    return mesh;
  }, py::arg("order") = 2, py::arg("periodic") = py::none(),
    py::arg("kelvin_translation") = py::none(), py::arg("kelvin_match") = py::none(),
    "Convert the current Cubit model to an in-memory Netgen mesh.");
  m.def("build_with_metadata", [](int order, const converter::NamedPeriodicContract *periodic,
                                  std::optional<std::array<double, 3>> translation,
                                  std::optional<double> match)
  {
    using namespace py::literals;
    converter::BuildMetadata metadata;
    auto mesh = converter::build(request(order, periodic, translation, match), &metadata);
    if (!mesh) throw std::runtime_error("Cubit mesh conversion failed");
    py::dict result("export_passed"_a = true, "n_elements"_a = mesh->GetNE(),
                    "n_points"_a = mesh->GetNP(), "order"_a = order,
                    "materials"_a = metadata.materials, "boundaries"_a = metadata.boundaries,
                    "mesh_only_materials"_a = metadata.mesh_only_materials, "edges"_a = metadata.edges,
                    "curving"_a = py::module_::import("json").attr("loads")(metadata.curving));
    if (!metadata.periodic_name.empty())
      {
        py::list descriptors, coefficients;
        for (const auto &[fd, bc] : metadata.periodic.descriptor_to_boundary)
          descriptors.append(py::dict("fd"_a = fd, "bc"_a = bc,
                                      "cubit_surface"_a = metadata.original_surfaces.at(fd - 1)));
        for (const auto &row : metadata.periodic.curved_transfers)
          coefficients.append(py::dict("entity"_a = row.face ? "face" : "edge",
                                       "master_topology_index"_a = row.master,
                                       "slave_topology_index"_a = row.slave, "mode"_a = row.mode,
                                       "sign"_a = row.sign, "original"_a = row.original,
                                       "expected"_a = row.expected));
        result["periodic_identification"] = py::dict(
          "name"_a = metadata.periodic_name, "nr"_a = 1,
          "type"_a = int(netgen::Identifications::PERIODIC),
          "pair_count"_a = metadata.periodic.point_pairs.size(),
          "max_distance"_a = metadata.periodic.maximum_distance,
          "descriptor_mapping"_a = descriptors, "curved_transfers"_a = coefficients);
      }
    return py::make_tuple(mesh, result);
  }, py::arg("order"), py::arg("periodic") = py::none(),
    py::arg("kelvin_translation") = py::none(), py::arg("kelvin_match") = py::none());
  m.def("curve", &converter::recurve, py::arg("mesh"), py::arg("order"));
  m.def("is_live", [](const std::shared_ptr<netgen::Mesh> &mesh)
  {
    return mesh && bool(std::dynamic_pointer_cast<converter::LiveCubitGeometry>(mesh->GetGeometry()));
  });
}
