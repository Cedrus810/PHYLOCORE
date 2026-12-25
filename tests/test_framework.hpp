#pragma once

#include "phylocore/phylocore.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace phylocore_test {

using namespace phylocore;

inline int failures = 0;

inline void check(bool condition, const std::string& message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
  }
}

inline bool near(double actual, double expected, double tolerance = 1e-9) {
  return std::isfinite(actual) && std::abs(actual - expected) <= tolerance;
}

template <typename Function>
inline void expect_throw(Function&& function, const std::string& message) {
  try {
    function();
  } catch (const std::exception&) {
    return;
  }
  std::cerr << "FAIL: expected exception: " << message << '\n';
  ++failures;
}

struct TempDir {
  std::filesystem::path path;
  TempDir() {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    path = std::filesystem::temp_directory_path() / ("phylocore-test-" + std::to_string(stamp));
    std::filesystem::create_directories(path);
  }
  ~TempDir() {
    std::error_code error;
    std::filesystem::remove_all(path, error);
  }
};

inline Alignment make_alignment(const std::vector<std::string>& sequences) {
  Alignment alignment;
  std::vector<std::string> labels;
  for (std::size_t i = 0; i < sequences.size(); ++i) {
    labels.push_back(std::string(1, static_cast<char>('a' + i)));
  }
  alignment.taxa = TaxonTable::from_labels(std::move(labels));
  alignment.sequences = sequences;
  alignment.site_weights.assign(sequences.front().size(), 1.0);
  alignment.partitions.assign(sequences.front().size(), {});
  alignment.validate();
  return alignment;
}

inline Alignment make_protein_alignment(const std::vector<std::string>& sequences) {
  Alignment alignment;
  std::vector<std::string> labels;
  for (std::size_t i = 0; i < sequences.size(); ++i) {
    labels.push_back(std::string(1, static_cast<char>('a' + i)));
  }
  alignment.taxa = TaxonTable::from_labels(std::move(labels));
  alignment.alphabet = "protein";
  alignment.sequences = sequences;
  alignment.site_weights.assign(sequences.front().size(), 1.0);
  alignment.partitions.assign(sequences.front().size(), {});
  alignment.validate();
  return alignment;
}

inline double path_length(const Tree& tree, int from, int to) {
  std::vector<double> distance(tree.adjacency.size(), 0.0);
  std::vector<bool> seen(tree.adjacency.size(), false);
  std::vector<int> queue{from};
  seen[from] = true;
  for (std::size_t cursor = 0; cursor < queue.size(); ++cursor) {
    const int node = queue[cursor];
    if (node == to) return distance[node];
    for (const auto& [next, edge_id] : tree.adjacency[node]) {
      if (seen[next]) continue;
      seen[next] = true;
      distance[next] = distance[node] + tree.edges[edge_id].length;
      queue.push_back(next);
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

inline double root_distance(const Tree& tree, int taxon) {
  return path_length(tree, tree.root, tree.taxon_node(taxon));
}

inline Tree four_taxon_tree(const std::vector<std::string>& labels,
                            const std::string& left_pair) {
  Tree tree;
  for (const auto& label : labels) tree.add_taxon(label);
  std::vector<int> left_indices;
  std::vector<int> right_indices;
  for (int i = 0; i < 4; ++i) {
    if (left_pair.find(static_cast<char>('a' + i)) != std::string::npos) {
      left_indices.push_back(i);
    } else {
      right_indices.push_back(i);
    }
  }
  const int root = tree.add_internal_node();
  const int left = tree.add_internal_node();
  tree.add_edge(root, left, 2.0);
  for (const int index : right_indices) tree.add_edge(root, tree.taxon_node(index), 1.0);
  for (const int index : left_indices) tree.add_edge(left, tree.taxon_node(index), 1.0);
  tree.root = root;
  tree.validate();
  return tree;
}

}  // namespace phylocore_test
