#pragma once

#include "phylocore/types.hpp"

#include <cstddef>
#include <vector>

namespace phylocore {

enum class TreeDistanceMetric {
  RobinsonFoulds,
  WeightedRobinsonFoulds,
};

struct TreeDistanceResult {
  double distance = 0.0;
  double normalized_distance = 0.0;
  std::size_t shared_splits = 0;
  std::size_t total_splits = 0;
  double total_branch_length_first = 0.0;
  double total_branch_length_second = 0.0;
};

TreeDistanceResult rf_distance(const Tree& first, const Tree& second);
TreeDistanceResult weighted_rf_distance(const Tree& first, const Tree& second);
TreeDistanceResult tree_distance(const Tree& first,
                                 const Tree& second,
                                 TreeDistanceMetric metric);

DistanceMatrix tree_distance_matrix(const std::vector<Tree>& trees,
                                    TreeDistanceMetric metric,
                                    bool normalized = false);

}  // namespace phylocore
