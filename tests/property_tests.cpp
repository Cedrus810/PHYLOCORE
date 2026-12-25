#include "test_framework.hpp"
#include "tests.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

namespace phylocore_test {
namespace {

double random_length(std::mt19937_64& rng) {
  std::uniform_real_distribution<double> distribution(0.05, 2.0);
  return distribution(rng);
}

Tree random_unrooted_tree(std::size_t taxon_count, std::mt19937_64& rng) {
  Tree tree;
  std::vector<int> active;
  for (std::size_t i = 0; i < taxon_count; ++i) {
    active.push_back(tree.add_taxon("t" + std::to_string(i)));
  }
  if (taxon_count == 1) {
    tree.root = active.front();
    tree.validate();
    return tree;
  }
  if (taxon_count == 2) {
    const int root = tree.add_internal_node();
    tree.add_edge(root, active[0], random_length(rng));
    tree.add_edge(root, active[1], random_length(rng));
    tree.root = root;
    tree.validate();
    return tree;
  }

  while (active.size() > 3) {
    std::uniform_int_distribution<std::size_t> index(0, active.size() - 1);
    auto first = index(rng);
    auto second = index(rng);
    while (second == first) second = index(rng);
    if (first > second) std::swap(first, second);
    const int a = active[first];
    const int b = active[second];
    const int joined = tree.add_internal_node();
    tree.add_edge(joined, a, random_length(rng));
    tree.add_edge(joined, b, random_length(rng));
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(second));
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(first));
    active.push_back(joined);
  }

  const int root = tree.add_internal_node();
  for (const int node : active) tree.add_edge(root, node, random_length(rng));
  tree.root = root;
  tree.validate();
  return tree;
}

std::vector<std::vector<double>> explicit_path_matrix(const Tree& tree) {
  const std::size_t pairs = tree.taxon_count() * (tree.taxon_count() - 1) / 2;
  std::vector<std::vector<double>> matrix(pairs,
                                          std::vector<double>(tree.edges.size(), 0.0));
  std::size_t row = 0;
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    for (std::size_t j = i + 1; j < tree.taxon_count(); ++j) {
      const int start = tree.taxon_node(i);
      const int target = tree.taxon_node(j);
      std::vector<int> parent(tree.adjacency.size(), -1);
      std::vector<int> parent_edge(tree.adjacency.size(), -1);
      std::vector<int> queue{start};
      parent[start] = start;
      for (std::size_t cursor = 0; cursor < queue.size() && parent[target] == -1; ++cursor) {
        const int node = queue[cursor];
        for (const auto& [next, edge] : tree.adjacency[node]) {
          if (parent[next] != -1) continue;
          parent[next] = node;
          parent_edge[next] = edge;
          queue.push_back(next);
        }
      }
      for (int node = target; node != start; node = parent[node]) {
        matrix[row][parent_edge[node]] = 1.0;
      }
      ++row;
    }
  }
  return matrix;
}

std::vector<double> explicit_forward(const std::vector<std::vector<double>>& matrix,
                                     const std::vector<double>& parameters) {
  std::vector<double> output(matrix.size(), 0.0);
  for (std::size_t row = 0; row < matrix.size(); ++row) {
    for (std::size_t column = 0; column < matrix[row].size(); ++column) {
      output[row] += matrix[row][column] * parameters[column];
    }
  }
  return output;
}

std::vector<double> explicit_adjoint(const std::vector<std::vector<double>>& matrix,
                                     const std::vector<double>& values) {
  std::vector<double> output(matrix.front().size(), 0.0);
  for (std::size_t row = 0; row < matrix.size(); ++row) {
    for (std::size_t column = 0; column < matrix[row].size(); ++column) {
      output[column] += matrix[row][column] * values[row];
    }
  }
  return output;
}

double tree_path_length(const Tree& tree, int from, int to) {
  std::vector<double> distance(tree.adjacency.size(), 0.0);
  std::vector<bool> seen(tree.adjacency.size(), false);
  std::vector<int> queue{from};
  seen[from] = true;
  for (std::size_t cursor = 0; cursor < queue.size(); ++cursor) {
    const int node = queue[cursor];
    if (node == to) return distance[node];
    for (const auto& [next, edge] : tree.adjacency[node]) {
      if (seen[next]) continue;
      seen[next] = true;
      distance[next] = distance[node] + tree.edges[edge].length;
      queue.push_back(next);
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

bool valid_dna(char state) {
  return state == 'A' || state == 'C' || state == 'G' || state == 'T';
}

}  // namespace

void test_property_random_tree_operator() {
  std::mt19937_64 rng(20261224);
  std::uniform_real_distribution<double> parameter_distribution(-0.5, 1.5);
  for (std::size_t taxa = 3; taxa <= 10; ++taxa) {
    for (int iteration = 0; iteration < 20; ++iteration) {
      const auto tree = random_unrooted_tree(taxa, rng);
      const TreePathOperator operator_(tree);
      check(operator_.parameter_count() == tree.edges.size(),
            "random binary tree has one parameter per edge");
      const auto matrix = explicit_path_matrix(tree);
      std::vector<double> parameters(operator_.parameter_count());
      for (auto& value : parameters) value = parameter_distribution(rng);
      const auto actual = operator_.forward(parameters);
      const auto expected = explicit_forward(matrix, parameters);
      check(actual.size() == expected.size(), "random operator output size");
      for (std::size_t i = 0; i < actual.size(); ++i) {
        check(near(actual[i], expected[i], 1e-12),
              "random operator forward matches explicit path matrix");
      }

      std::vector<double> pair_values(operator_.pair_count());
      for (auto& value : pair_values) value = parameter_distribution(rng);
      const auto adjoint = operator_.adjoint(pair_values);
      const auto expected_adjoint = explicit_adjoint(matrix, pair_values);
      for (std::size_t i = 0; i < adjoint.size(); ++i) {
        check(near(adjoint[i], expected_adjoint[i], 1e-12),
              "random operator adjoint matches explicit matrix transpose");
      }

      const auto hvp = operator_.hessian_vector_product(parameters, parameters);
      const auto ax = explicit_forward(matrix, parameters);
      const auto expected_hvp = explicit_adjoint(matrix, ax);
      for (std::size_t i = 0; i < hvp.size(); ++i) {
        check(near(hvp[i], expected_hvp[i], 1e-12),
              "random operator HVP matches explicit A^T A");
      }

      std::vector<std::pair<std::size_t, std::size_t>> all_pairs;
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) all_pairs.emplace_back(i, j);
      }
      std::shuffle(all_pairs.begin(), all_pairs.end(), rng);
      std::uniform_int_distribution<std::size_t> subset_size(1, all_pairs.size());
      all_pairs.resize(subset_size(rng));
      const TreePathOperator sparse_operator(tree, all_pairs);
      const auto sparse_forward = sparse_operator.forward(parameters);
      std::vector<double> full_pair_values(operator_.pair_count(), 0.0);
      std::vector<double> sparse_pair_values(all_pairs.size());
      std::vector<std::size_t> full_indices(all_pairs.size());
      for (std::size_t pair = 0; pair < all_pairs.size(); ++pair) {
        std::size_t full_index = 0;
        bool found = false;
        for (std::size_t i = 0; i < taxa && !found; ++i) {
          for (std::size_t j = i + 1; j < taxa; ++j) {
            if (all_pairs[pair].first == i && all_pairs[pair].second == j) {
              found = true;
              break;
            }
            ++full_index;
          }
        }
        full_indices[pair] = full_index;
        const double value = parameter_distribution(rng);
        sparse_pair_values[pair] = value;
        full_pair_values[full_index] = value;
      }
      for (std::size_t pair = 0; pair < all_pairs.size(); ++pair) {
        check(near(sparse_forward[pair], actual[full_indices[pair]], 1e-12),
              "sparse operator forward matches full operator subset");
      }
      const auto sparse_adjoint = sparse_operator.adjoint(sparse_pair_values);
      const auto full_adjoint = operator_.adjoint(full_pair_values);
      for (std::size_t i = 0; i < sparse_adjoint.size(); ++i) {
        check(near(sparse_adjoint[i], full_adjoint[i], 1e-12),
              "sparse operator adjoint matches full operator subset");
      }
    }
  }
}

void test_property_label_permutation() {
  std::mt19937_64 rng(20261225);
  std::uniform_real_distribution<double> distance_distribution(0.1, 2.0);
  for (std::size_t taxa = 5; taxa <= 9; ++taxa) {
    for (int iteration = 0; iteration < 20; ++iteration) {
      DistanceMatrix original(taxa);
      std::vector<std::string> labels;
      for (std::size_t i = 0; i < taxa; ++i) labels.push_back("taxon" + std::to_string(i));
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double value = distance_distribution(rng);
          original(i, j) = value;
          original(j, i) = value;
        }
      }

      std::vector<std::size_t> permutation(taxa);
      std::iota(permutation.begin(), permutation.end(), 0);
      std::shuffle(permutation.begin(), permutation.end(), rng);
      std::vector<std::size_t> inverse(taxa);
      std::vector<std::string> permuted_labels;
      DistanceMatrix permuted(taxa);
      for (std::size_t i = 0; i < taxa; ++i) {
        inverse[permutation[i]] = i;
        permuted_labels.push_back(labels[permutation[i]]);
      }
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = 0; j < taxa; ++j) {
          permuted(i, j) = original(permutation[i], permutation[j]);
        }
      }

      const auto first = neighbor_joining(original, labels);
      const auto second = neighbor_joining(permuted, permuted_labels);
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double first_length =
              tree_path_length(first, first.taxon_node(i), first.taxon_node(j));
          const double second_length = tree_path_length(
              second, second.taxon_node(inverse[i]), second.taxon_node(inverse[j]));
          check(near(first_length, second_length, 1e-9),
                "NJ pairwise paths are invariant under label permutation");
        }
      }
    }
  }
}

void test_property_missing_distance_oracle() {
  std::mt19937_64 rng(20261226);
  const std::string states = "ACGTN-";
  std::uniform_int_distribution<std::size_t> state_index(0, states.size() - 1);
  std::uniform_real_distribution<double> weight_distribution(0.5, 2.0);
  for (int iteration = 0; iteration < 50; ++iteration) {
    const std::size_t taxa = 2 + static_cast<std::size_t>(rng() % 7);
    const std::size_t length = 64 + static_cast<std::size_t>(rng() % 137);
    Alignment alignment;
    std::vector<std::string> labels;
    for (std::size_t i = 0; i < taxa; ++i) labels.push_back("t" + std::to_string(i));
    alignment.taxa = TaxonTable::from_labels(std::move(labels));
    for (std::size_t i = 0; i < taxa; ++i) {
      std::string sequence;
      for (std::size_t site = 0; site < length; ++site) {
        sequence.push_back(states[state_index(rng)]);
      }
      alignment.sequences.push_back(std::move(sequence));
    }
    for (std::size_t site = 0; site < length; ++site) {
      alignment.site_weights.push_back(iteration % 2 == 0
          ? static_cast<double>(1 + rng() % 3)
          : weight_distribution(rng));
    }
    alignment.partitions.assign(length, {});
    alignment.validate();

    const auto distances = compute_distance(alignment, "p");
    const auto k80_distances = compute_distance(alignment, "k80");
    for (std::size_t i = 0; i < taxa; ++i) {
      for (std::size_t j = i + 1; j < taxa; ++j) {
        double valid = 0.0;
        double mismatches = 0.0;
        double transitions = 0.0;
        double transversions = 0.0;
        for (std::size_t site = 0; site < length; ++site) {
          const char a = alignment.sequences[i][site];
          const char b = alignment.sequences[j][site];
          if (!valid_dna(a) || !valid_dna(b)) continue;
          const double weight = alignment.site_weights[site];
          valid += weight;
          if (a == b) continue;
          mismatches += weight;
          const bool transition = (a == 'A' && b == 'G') || (a == 'G' && b == 'A') ||
                                  (a == 'C' && b == 'T') || (a == 'T' && b == 'C');
          if (transition) transitions += weight;
          else transversions += weight;
        }
        if (valid == 0.0) {
          check(std::isnan(distances(i, j)), "missing-data oracle expects NaN");
          check(std::isnan(k80_distances(i, j)), "missing-data K80 oracle expects NaN");
        } else {
          check(near(distances(i, j), mismatches / valid, 1e-12),
                "weighted p-distance matches independent missing-data oracle");
          const double ti = transitions / valid;
          const double tv = transversions / valid;
          const double argument_p = 1.0 - 2.0 * ti - tv;
          const double argument_q = 1.0 - 2.0 * tv;
          if (argument_p <= 0.0 || argument_q <= 0.0) {
            check(std::isinf(k80_distances(i, j)), "saturated K80 oracle expects infinity");
          } else {
            const double expected = -0.5 * std::log(argument_p) -
                                     0.25 * std::log(argument_q);
            check(near(k80_distances(i, j), expected, 1e-12),
                  "K80 matches independent transition/transversion oracle");
          }
        }
      }
    }
  }
}

void test_property_bootstrap_invariants() {
  std::mt19937_64 rng(20261227);
  const std::string states = "ACGTN";
  std::uniform_int_distribution<std::size_t> state_index(0, states.size() - 1);
  for (int iteration = 0; iteration < 30; ++iteration) {
    const std::size_t taxa = 2 + static_cast<std::size_t>(rng() % 9);
    const std::size_t length = 1 + static_cast<std::size_t>(rng() % 40);
    Alignment alignment;
    std::vector<std::string> labels;
    for (std::size_t i = 0; i < taxa; ++i) labels.push_back("t" + std::to_string(i));
    alignment.taxa = TaxonTable::from_labels(std::move(labels));
    for (std::size_t i = 0; i < taxa; ++i) {
      std::string sequence;
      for (std::size_t site = 0; site < length; ++site) {
        sequence.push_back(states[state_index(rng)]);
      }
      alignment.sequences.push_back(std::move(sequence));
    }
    for (std::size_t site = 0; site < length; ++site) {
      alignment.site_weights.push_back(static_cast<double>(1 + rng() % 3));
    }
    alignment.partitions.assign(length, {});
    alignment.validate();
    const auto patterns = compress_patterns(alignment);
    const double expected_total =
        std::accumulate(alignment.site_weights.begin(), alignment.site_weights.end(), 0.0);

    std::mt19937_64 first(static_cast<std::uint64_t>(iteration));
    std::mt19937_64 second(static_cast<std::uint64_t>(iteration));
    const auto first_weights = bootstrap_weights(patterns, first);
    const auto second_weights = bootstrap_weights(patterns, second);
    check(first_weights == second_weights, "bootstrap weights are deterministic");
    check(near(std::accumulate(first_weights.begin(), first_weights.end(), 0.0),
               expected_total),
          "bootstrap weights preserve total site weight");
    for (const double weight : first_weights) {
      check(weight >= 0.0 && std::floor(weight) == weight,
            "bootstrap pattern counts are non-negative integers");
    }
  }
}

}  // namespace phylocore_test
