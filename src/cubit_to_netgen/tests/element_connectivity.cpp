#include "ElementConnectivity.hpp"

int main ()
{
  const std::vector<int> elements{42};
  auto fingerprint_input = [&] (const std::vector<int> & nodes)
  {
    std::vector<std::vector<int>> records;
    cubit_to_netgen::fingerprint_element_connectivity(elements,
      [&] (int id)
      {
        if (id != 42) throw std::runtime_error("Unexpected element ID");
        return nodes;
      },
      [&] (const std::vector<int> & ids) { records.push_back(ids); });
    return records;
  };
  const auto before = fingerprint_input({1, 2, 3, 4});
  const auto after = fingerprint_input({1, 3, 2, 4});
  if (before != std::vector<std::vector<int>>{{42}, {1, 2, 3, 4}} ||
      after != std::vector<std::vector<int>>{{42}, {1, 3, 2, 4}})
    throw std::runtime_error("Reordering the same element nodes must change the fingerprint input");
}
