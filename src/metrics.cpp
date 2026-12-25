#include "phylocore/metrics.hpp"

#include "phylocore/ensemble.hpp"
#include "tree_internal.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>

namespace phylocore {
namespace {

std::vector<std::uint64_t> remap_split(const std::vector<std::uint64_t>& mask,
                                       const std::vector<int>& taxon_map,
                                       std::size_t taxon_count) {
  std::vector<std::uint64_t> result(mask.size(), 0);
  for (std::size_t local = 0; local < taxon_count; ++local) {
    if (!contains(mask, local)) continue;
    const auto canonical = static_cast<std::size_t>(taxon_map[local]);
    result[canonical / 64] |= std::uint64_t{1} << (canonical % 64);
  }
  return canonical_split(std::move(result), taxon_count);
}

std::vector<int> taxon_map(const Tree& reference, const Tree& tree) {
  if (reference.taxon_count() != tree.taxon_count()) {
    throw Error("tree distance requires the same taxon count");
  }
  std::map<std::string, std::size_t> index;
  for (std::size_t i = 0; i < reference.taxon_count(); ++i) {
    index.emplace(reference.taxon_labels[i].value(), i);
  }
  std::vector<int> result(tree.taxon_count());
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    const auto it = index.find(tree.taxon_labels[i].value());
    if (it == index.end()) {
      throw Error("tree distance requires the same taxon labels");
    }
    result[i] = static_cast<int>(it->second);
  }
  return result;
}

using SplitLengths = std::map<std::vector<std::uint64_t>, double>;

SplitLengths canonical_splits(const Tree& tree, const std::vector<int>& mapping) {
  SplitLengths result;
  for (const auto& split : extract_splits(tree)) {
    result.emplace(remap_split(split.mask, mapping, tree.taxon_count()), split.mean_length);
  }
  return result;
}

double total_branch_length(const Tree& tree) {
  double result = 0.0;
  for (const auto& edge : tree.edges) result += std::abs(edge.length);
  return result;
}

}  // namespace

TreeDistanceResult rf_distance(const Tree& first, const Tree& second) {
  first.validate();
  second.validate();
  const auto second_map = taxon_map(first, second);
  std::vector<int> identity(first.taxon_count());
  for (std::size_t i = 0; i < identity.size(); ++i) {
    identity[i] = static_cast<int>(i);
  }
  const auto first_splits = canonical_splits(first, identity);
  const auto second_splits = canonical_splits(second, second_map);

  std::size_t shared = 0;
  for (const auto& [mask, length] : first_splits) {
    (void)length;
    if (second_splits.contains(mask)) ++shared;
  }
  const std::size_t union_size = first_splits.size() + second_splits.size() - shared;
  TreeDistanceResult result;
  result.shared_splits = shared;
  result.total_splits = union_size;
  result.distance = static_cast<double>(first_splits.size() + second_splits.size() -
                                        2 * shared);
  const double denominator = static_cast<double>(first_splits.size() + second_splits.size());
  result.normalized_distance = denominator > 0.0 ? result.distance / denominator : 0.0;
  result.total_branch_length_first = total_branch_length(first);
  result.total_branch_length_second = total_branch_length(second);
  return result;
}

TreeDistanceResult weighted_rf_distance(const Tree& first, const Tree& second) {
  first.validate();
  second.validate();
  const auto second_map = taxon_map(first, second);
  std::vector<int> identity(first.taxon_count());
  for (std::size_t i = 0; i < identity.size(); ++i) {
    identity[i] = static_cast<int>(i);
  }
  const auto first_splits = canonical_splits(first, identity);
  const auto second_splits = canonical_splits(second, second_map);

  std::set<std::vector<std::uint64_t>> all_splits;
  for (const auto& [mask, length] : first_splits) {
    (void)length;
    all_splits.insert(mask);
  }
  for (const auto& [mask, length] : second_splits) {
    (void)length;
    all_splits.insert(mask);
  }

  TreeDistanceResult result;
  result.total_splits = all_splits.size();
  for (const auto& mask : all_splits) {
    const auto first_it = first_splits.find(mask);
    const auto second_it = second_splits.find(mask);
    if (first_it != first_splits.end() && second_it != second_splits.end()) {
      ++result.shared_splits;
      result.distance += std::abs(first_it->second - second_it->second);
    } else if (first_it != first_splits.end()) {
      result.distance += std::abs(first_it->second);
    } else {
      result.distance += std::abs(second_it->second);
    }
  }

  const auto first_terminal = terminal_branch_lengths(first);
  const auto second_terminal_local = terminal_branch_lengths(second);
  std::vector<double> second_terminal(first.taxon_count(), 0.0);
  for (std::size_t local = 0; local < second_terminal_local.size(); ++local) {
    second_terminal[second_map[local]] = second_terminal_local[local];
  }
  for (std::size_t i = 0; i < first_terminal.size(); ++i) {
    result.distance += std::abs(first_terminal[i] - second_terminal[i]);
  }
  result.total_branch_length_first = total_branch_length(first);
  result.total_branch_length_second = total_branch_length(second);
  const double denominator =
      result.total_branch_length_first + result.total_branch_length_second;
  result.normalized_distance = denominator > 0.0 ? result.distance / denominator : 0.0;
  return result;
}

TreeDistanceResult tree_distance(const Tree& first,
                                 const Tree& second,
                                 TreeDistanceMetric metric) {
  if (metric == TreeDistanceMetric::RobinsonFoulds) return rf_distance(first, second);
  return weighted_rf_distance(first, second);
}

DistanceMatrix tree_distance_matrix(const std::vector<Tree>& trees,
                                    TreeDistanceMetric metric,
                                    bool normalized) {
  if (trees.empty()) throw Error("cannot compute a distance matrix for an empty ensemble");
  DistanceMatrix matrix(trees.size());
  matrix.model = metric == TreeDistanceMetric::RobinsonFoulds ? "rf" : "weighted-rf";
  if (normalized) matrix.model += "-normalized";
  for (std::size_t i = 0; i < trees.size(); ++i) {
    for (std::size_t j = i + 1; j < trees.size(); ++j) {
      const auto result = tree_distance(trees[i], trees[j], metric);
      matrix(i, j) = normalized ? result.normalized_distance : result.distance;
      matrix(j, i) = matrix(i, j);
    }
  }
  matrix.validate();
  return matrix;
}

}  // namespace phylocore
