#include "test_framework.hpp"
#include "tests.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <numeric>
#include <random>
#include <set>

namespace phylocore_test {
namespace {

Tree reference_neighbor_joining(const DistanceMatrix& matrix,
                                const std::vector<std::string>& labels) {
  Tree tree;
  for (const auto& label : labels) tree.add_taxon(label);
  const std::size_t n = matrix.size();
  if (n == 1) {
    tree.root = 0;
    tree.validate();
    return tree;
  }
  if (n == 2) {
    const int root = tree.add_internal_node();
    tree.add_edge(root, 0, matrix(0, 1) / 2.0);
    tree.add_edge(root, 1, matrix(0, 1) / 2.0);
    tree.root = root;
    tree.validate();
    return tree;
  }

  const std::size_t stride = 2 * n + 2;
  std::vector<double> distances(stride * stride, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) distances[i * stride + j] = matrix(i, j);
  }
  std::vector<int> active(n);
  std::iota(active.begin(), active.end(), 0);
  while (active.size() > 3) {
    const std::size_t m = active.size();
    std::vector<double> row_sum(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
      for (std::size_t j = 0; j < m; ++j) {
        if (i != j) row_sum[i] += distances[active[i] * stride + active[j]];
      }
    }
    std::size_t best_i = 0;
    std::size_t best_j = 1;
    double best_score = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < m; ++i) {
      for (std::size_t j = i + 1; j < m; ++j) {
        const double dij = distances[active[i] * stride + active[j]];
        const double score = (static_cast<double>(m) - 2.0) * dij - row_sum[i] - row_sum[j];
        if (score < best_score) {
          best_score = score;
          best_i = i;
          best_j = j;
        }
      }
    }
    const int a = active[best_i];
    const int b = active[best_j];
    const int joined = tree.add_internal_node();
    const double dab = distances[a * stride + b];
    const double denominator = 2.0 * (static_cast<double>(m) - 2.0);
    const double la = 0.5 * dab + (row_sum[best_i] - row_sum[best_j]) / denominator;
    tree.add_edge(joined, a, la);
    tree.add_edge(joined, b, dab - la);
    std::vector<double> updated(stride, 0.0);
    for (std::size_t k = 0; k < m; ++k) {
      if (k == best_i || k == best_j) continue;
      const int c = active[k];
      updated[c] = 0.5 * (distances[a * stride + c] + distances[b * stride + c] - dab);
      if (updated[c] < 0.0 && updated[c] > -1e-12) updated[c] = 0.0;
    }
    for (std::size_t k = 0; k < m; ++k) {
      if (k == best_i || k == best_j) continue;
      const int c = active[k];
      distances[joined * stride + c] = updated[c];
      distances[c * stride + joined] = updated[c];
    }
    distances[joined * stride + joined] = 0.0;
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(best_j));
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(best_i));
    active.push_back(joined);
  }

  const int a = active[0];
  const int b = active[1];
  const int c = active[2];
  const double dab = distances[a * stride + b];
  const double dac = distances[a * stride + c];
  const double dbc = distances[b * stride + c];
  const int root = tree.add_internal_node();
  tree.add_edge(root, a, 0.5 * (dab + dac - dbc));
  tree.add_edge(root, b, 0.5 * (dab + dbc - dac));
  tree.add_edge(root, c, 0.5 * (dac + dbc - dab));
  tree.root = root;
  tree.validate();
  return tree;
}

Tree reference_bionj(const DistanceMatrix& matrix,
                     const std::vector<std::string>& labels) {
  Tree tree;
  for (const auto& label : labels) tree.add_taxon(label);
  const std::size_t n = matrix.size();
  if (n == 1) {
    tree.root = 0;
    tree.validate();
    return tree;
  }
  if (n == 2) {
    const int root = tree.add_internal_node();
    tree.add_edge(root, 0, matrix(0, 1) / 2.0);
    tree.add_edge(root, 1, matrix(0, 1) / 2.0);
    tree.root = root;
    tree.validate();
    return tree;
  }

  const std::size_t stride = 2 * n + 2;
  std::vector<double> distances(stride * stride, 0.0);
  std::vector<double> variances(stride * stride, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) {
      distances[i * stride + j] = matrix(i, j);
      variances[i * stride + j] = matrix(i, j);
    }
  }
  std::vector<int> active(n);
  std::iota(active.begin(), active.end(), 0);
  while (active.size() > 3) {
    const std::size_t m = active.size();
    std::vector<double> row_sum(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
      for (std::size_t j = 0; j < m; ++j) {
        if (i != j) row_sum[i] += distances[active[i] * stride + active[j]];
      }
    }
    std::size_t best_i = 0;
    std::size_t best_j = 1;
    double best_score = std::numeric_limits<double>::infinity();
    auto better_score = [&](double score) {
      if (!std::isfinite(best_score)) return true;
      const double scale = std::max({1.0, std::abs(score), std::abs(best_score)});
      return score < best_score - 1e-12 * scale;
    };
    for (std::size_t i = 0; i < m; ++i) {
      for (std::size_t j = i + 1; j < m; ++j) {
        const double dij = distances[active[i] * stride + active[j]];
        const double score = (static_cast<double>(m) - 2.0) * dij - row_sum[i] - row_sum[j];
        if (better_score(score)) {
          best_score = score;
          best_i = i;
          best_j = j;
        }
      }
    }
    const int a = active[best_i];
    const int b = active[best_j];
    const int joined = tree.add_internal_node();
    const double dab = distances[a * stride + b];
    const double vab = variances[a * stride + b];
    const double denominator = 2.0 * (static_cast<double>(m) - 2.0);
    const double la = 0.5 * dab + (row_sum[best_i] - row_sum[best_j]) / denominator;
    const double lb = dab - la;
    double lambda = 0.5;
    if (vab != 0.0) {
      double variance_difference = 0.0;
      for (const int c : active) {
        if (c == a || c == b) continue;
        variance_difference += variances[b * stride + c] - variances[a * stride + c];
      }
      lambda = std::clamp(0.5 + variance_difference / (denominator * vab), 0.0, 1.0);
    }
    tree.add_edge(joined, a, la);
    tree.add_edge(joined, b, lb);

    std::vector<double> updated(stride, 0.0);
    std::vector<double> updated_variance(stride, 0.0);
    for (std::size_t k = 0; k < m; ++k) {
      if (k == best_i || k == best_j) continue;
      const int c = active[k];
      updated[c] = lambda * (distances[a * stride + c] - la) +
                   (1.0 - lambda) * (distances[b * stride + c] - lb);
      updated_variance[c] =
          lambda * variances[a * stride + c] +
          (1.0 - lambda) * variances[b * stride + c] -
          lambda * (1.0 - lambda) * vab;
      if (updated[c] < 0.0 && updated[c] > -1e-12) updated[c] = 0.0;
    }
    for (std::size_t k = 0; k < m; ++k) {
      if (k == best_i || k == best_j) continue;
      const int c = active[k];
      distances[joined * stride + c] = updated[c];
      distances[c * stride + joined] = updated[c];
      variances[joined * stride + c] = updated_variance[c];
      variances[c * stride + joined] = updated_variance[c];
    }
    distances[joined * stride + joined] = 0.0;
    variances[joined * stride + joined] = 0.0;
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(best_j));
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(best_i));
    active.push_back(joined);
  }

  const int a = active[0];
  const int b = active[1];
  const int c = active[2];
  const double dab = distances[a * stride + b];
  const double dac = distances[a * stride + c];
  const double dbc = distances[b * stride + c];
  const int root = tree.add_internal_node();
  tree.add_edge(root, a, 0.5 * (dab + dac - dbc));
  tree.add_edge(root, b, 0.5 * (dab + dbc - dac));
  tree.add_edge(root, c, 0.5 * (dac + dbc - dab));
  tree.root = root;
  tree.validate();
  return tree;
}

}  // namespace

void test_tree_builders() {
  DistanceMatrix matrix(4);
  const double distances[4][4] = {{0, 2, 4, 4}, {2, 0, 4, 4}, {4, 4, 0, 2}, {4, 4, 2, 0}};
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = 0; j < 4; ++j) matrix(i, j) = distances[i][j];
  }
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  const auto nj = neighbor_joining(matrix, labels);
  const auto splits = extract_splits(nj);
  check(splits.size() == 1, "NJ split count");
  check((splits[0].mask[0] & 0b0011U) == 0b0011U, "NJ recovers ab|cd split");
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = i + 1; j < 4; ++j) {
      check(near(path_length(nj, nj.taxon_node(i), nj.taxon_node(j)), matrix(i, j)),
            "NJ path lengths reproduce additive distances");
    }
  }

  const auto upgma_tree = upgma(matrix, labels);
  for (std::size_t i = 0; i < 4; ++i) {
    check(near(root_distance(upgma_tree, i), 2.0), "UPGMA ultrametric root-to-tip distance");
  }

  DistanceMatrix ties(4);
  const auto tied_first = neighbor_joining(ties, labels);
  const auto tied_second = neighbor_joining(ties, labels);
  check(to_newick(tied_first) == to_newick(tied_second), "NJ tie-breaking is deterministic");
}

void test_nj_reference() {
  std::mt19937_64 rng(20261230);
  std::uniform_real_distribution<double> distance_distribution(0.01, 10.0);
  for (std::size_t taxa = 4; taxa <= 12; ++taxa) {
    for (int iteration = 0; iteration < 50; ++iteration) {
      DistanceMatrix matrix(taxa);
      std::vector<std::string> labels;
      for (std::size_t i = 0; i < taxa; ++i) labels.push_back("t" + std::to_string(i));
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double value = distance_distribution(rng);
          matrix(i, j) = value;
          matrix(j, i) = value;
        }
      }
      const auto actual = neighbor_joining(matrix, labels);
      const auto expected = reference_neighbor_joining(matrix, labels);
      const auto actual_splits = extract_splits(actual);
      const auto expected_splits = extract_splits(expected);
      std::set<std::vector<std::uint64_t>> actual_masks;
      std::set<std::vector<std::uint64_t>> expected_masks;
      for (const auto& split : actual_splits) actual_masks.insert(split.mask);
      for (const auto& split : expected_splits) expected_masks.insert(split.mask);
      check(actual_masks == expected_masks, "incremental NJ topology matches scalar reference");
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          check(near(path_length(actual, actual.taxon_node(i), actual.taxon_node(j)),
                     path_length(expected, expected.taxon_node(i), expected.taxon_node(j)),
                     1e-9),
                "incremental NJ path lengths match scalar reference");
        }
      }
    }
  }

  DistanceMatrix zeros(6);
  const std::vector<std::string> labels{"a", "b", "c", "d", "e", "f"};
  check(to_newick(neighbor_joining(zeros, labels)) ==
            to_newick(reference_neighbor_joining(zeros, labels)),
        "incremental NJ preserves all-zero tie-breaking");
}

void test_bionj_reference() {
  std::mt19937_64 rng(20261231);
  std::uniform_real_distribution<double> distance_distribution(0.01, 10.0);
  bool observed_difference_from_nj = false;
  for (std::size_t taxa = 4; taxa <= 12; ++taxa) {
    for (int iteration = 0; iteration < 50; ++iteration) {
      DistanceMatrix matrix(taxa);
      std::vector<std::string> labels;
      for (std::size_t i = 0; i < taxa; ++i) labels.push_back("t" + std::to_string(i));
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double value = distance_distribution(rng);
          matrix(i, j) = value;
          matrix(j, i) = value;
        }
      }
      const auto actual = bionj(matrix, labels);
      const auto expected = reference_bionj(matrix, labels);
      const auto actual_splits = extract_splits(actual);
      const auto expected_splits = extract_splits(expected);
      std::set<std::vector<std::uint64_t>> actual_masks;
      std::set<std::vector<std::uint64_t>> expected_masks;
      for (const auto& split : actual_splits) actual_masks.insert(split.mask);
      for (const auto& split : expected_splits) expected_masks.insert(split.mask);
      check(actual_masks == expected_masks, "BIONJ topology matches scalar reference");
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double actual_length =
              path_length(actual, actual.taxon_node(i), actual.taxon_node(j));
          const double expected_length =
              path_length(expected, expected.taxon_node(i), expected.taxon_node(j));
          check(near(actual_length, expected_length, 1e-9),
                "BIONJ path lengths match scalar reference");
        }
      }
      const auto nj = neighbor_joining(matrix, labels);
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double bionj_length =
              path_length(actual, actual.taxon_node(i), actual.taxon_node(j));
          const double nj_length = path_length(nj, nj.taxon_node(i), nj.taxon_node(j));
          if (std::abs(bionj_length - nj_length) > 1e-6) observed_difference_from_nj = true;
        }
      }
    }
  }
  check(observed_difference_from_nj, "BIONJ is distinct from NJ on random matrices");

  DistanceMatrix zeros(6);
  const std::vector<std::string> labels{"a", "b", "c", "d", "e", "f"};
  check(to_newick(bionj(zeros, labels)) == to_newick(reference_bionj(zeros, labels)),
        "BIONJ preserves all-zero tie-breaking");
}

void test_dynamic_nj_reference() {
  std::mt19937_64 rng(20270101);
  std::uniform_real_distribution<double> distance_distribution(0.01, 10.0);
  auto check_same_tree = [](const Tree& dynamic, const Tree& canonical) {
    check(dynamic.taxon_count() == canonical.taxon_count(),
          "dynamic NJ taxon count matches canonical NJ");
    const auto dynamic_splits = extract_splits(dynamic);
    const auto canonical_splits = extract_splits(canonical);
    std::set<std::vector<std::uint64_t>> dynamic_masks;
    std::set<std::vector<std::uint64_t>> canonical_masks;
    for (const auto& split : dynamic_splits) dynamic_masks.insert(split.mask);
    for (const auto& split : canonical_splits) canonical_masks.insert(split.mask);
    check(dynamic_masks == canonical_masks,
          "dynamic NJ topology matches canonical NJ");
    for (std::size_t i = 0; i < dynamic.taxon_count(); ++i) {
      for (std::size_t j = i + 1; j < dynamic.taxon_count(); ++j) {
        check(near(path_length(dynamic, dynamic.taxon_node(i), dynamic.taxon_node(j)),
                   path_length(canonical, canonical.taxon_node(i), canonical.taxon_node(j)),
                   1e-9),
              "dynamic NJ path lengths match canonical NJ");
      }
    }
  };

  for (std::size_t taxa = 4; taxa <= 64; ++taxa) {
    const int iterations = taxa <= 16 ? 100 : (taxa <= 32 ? 30 : 5);
    for (int iteration = 0; iteration < iterations; ++iteration) {
      DistanceMatrix matrix(taxa);
      std::vector<std::string> labels;
      for (std::size_t i = 0; i < taxa; ++i) labels.push_back("t" + std::to_string(i));
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double value = distance_distribution(rng);
          matrix(i, j) = value;
          matrix(j, i) = value;
        }
      }
      check_same_tree(dynamic_neighbor_joining(matrix, labels),
                      neighbor_joining(matrix, labels));
    }
  }

  for (const std::size_t taxa : {65U, 80U}) {
    for (int iteration = 0; iteration < 2; ++iteration) {
      DistanceMatrix matrix(taxa);
      std::vector<std::string> labels;
      for (std::size_t i = 0; i < taxa; ++i) labels.push_back("t" + std::to_string(i));
      for (std::size_t i = 0; i < taxa; ++i) {
        for (std::size_t j = i + 1; j < taxa; ++j) {
          const double value = distance_distribution(rng);
          matrix(i, j) = value;
          matrix(j, i) = value;
        }
      }
      check_same_tree(dynamic_neighbor_joining(matrix, labels),
                      neighbor_joining(matrix, labels));
    }
  }

  for (const std::size_t taxa : {6U, 10U, 20U, 65U}) {
    DistanceMatrix zeros(taxa);
    std::vector<std::string> labels;
    for (std::size_t i = 0; i < taxa; ++i) labels.push_back("t" + std::to_string(i));
    check_same_tree(dynamic_neighbor_joining(zeros, labels),
                    neighbor_joining(zeros, labels));
  }

  DistanceMatrix matrix(8);
  std::vector<std::string> labels;
  for (std::size_t i = 0; i < matrix.size(); ++i) labels.push_back("t" + std::to_string(i));
  for (std::size_t i = 0; i < matrix.size(); ++i) {
    for (std::size_t j = i + 1; j < matrix.size(); ++j) {
      const double value = distance_distribution(rng);
      matrix(i, j) = value;
      matrix(j, i) = value;
    }
  }
  std::vector<std::size_t> permutation(matrix.size());
  std::iota(permutation.begin(), permutation.end(), 0);
  std::shuffle(permutation.begin(), permutation.end(), rng);
  std::vector<std::string> permuted_labels;
  DistanceMatrix permuted(matrix.size());
  for (std::size_t i = 0; i < matrix.size(); ++i) {
    permuted_labels.push_back(labels[permutation[i]]);
    for (std::size_t j = 0; j < matrix.size(); ++j) {
      permuted(i, j) = matrix(permutation[i], permutation[j]);
    }
  }
  check_same_tree(dynamic_neighbor_joining(permuted, permuted_labels),
                  neighbor_joining(permuted, permuted_labels));
}

}  // namespace phylocore_test
