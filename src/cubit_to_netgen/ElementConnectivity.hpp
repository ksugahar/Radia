#pragma once

#include <stdexcept>
#include <vector>

namespace cubit_to_netgen
{
  template <typename Connectivity, typename MixIds>
  void fingerprint_element_connectivity(const std::vector<int> & elements,
                                        Connectivity connectivity, MixIds mix_ids)
  {
    mix_ids(elements);
    for (int id : elements)
      {
        const auto nodes = connectivity(id);
        if (nodes.empty())
          throw std::runtime_error("Cubit element has no connectivity");
        mix_ids(nodes);
      }
  }
}
