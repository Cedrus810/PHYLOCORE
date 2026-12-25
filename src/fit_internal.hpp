#pragma once

#include "phylocore/optimize.hpp"

#include <cstddef>
#include <utility>
#include <vector>

namespace phylocore::detail {

struct FitObservations {
  std::vector<std::size_t> tree_to_distance;
  std::vector<std::pair<std::size_t, std::size_t>> pairs;
  std::vector<double> value;
  std::vector<double> weight;
};

FitObservations collect_fit_observations(const Tree& tree,
                                         const DistanceMatrix& distances,
                                         const std::vector<std::string>& distance_labels,
                                         const FitOptions& options);

}  // namespace phylocore::detail
