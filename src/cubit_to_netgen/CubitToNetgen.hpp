#pragma once
#include "NamedPeriodicIdentification.hpp"
#include <optional>

namespace cubit_to_netgen {
struct Request
{
  int order = 2;
  bool has_periodic = false;
  NamedPeriodicContract periodic;
  std::optional<std::array<double, 3>> kelvin_translation;
  double kelvin_match = 0;
};

struct BuildMetadata
{
  std::map<std::string, double> materials, boundaries, edges;
  std::vector<std::string> mesh_only_materials;
  std::vector<int> original_surfaces;
  std::string curving, periodic_name;
  NamedPeriodicResult periodic;
};

std::shared_ptr<netgen::Mesh> build(const Request & request, BuildMetadata *metadata = nullptr);
}
