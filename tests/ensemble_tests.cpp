#include "test_framework.hpp"
#include "tests.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <numeric>
#include <random>

namespace phylocore_test {
namespace {

Tree random_ensemble_tree(std::size_t taxon_count, std::mt19937_64& rng) {
  Tree tree;
  std::vector<int> active;
  for (std::size_t i = 0; i < taxon_count; ++i) {
    active.push_back(tree.add_taxon("t" + std::to_string(i)));
  }
  std::uniform_real_distribution<double> length(0.05, 2.0);
  while (active.size() > 3) {
    std::uniform_int_distribution<std::size_t> index(0, active.size() - 1);
    auto first = index(rng);
    auto second = index(rng);
    while (second == first) second = index(rng);
    if (first > second) std::swap(first, second);
    const int joined = tree.add_internal_node();
    tree.add_edge(joined, active[first], length(rng));
    tree.add_edge(joined, active[second], length(rng));
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(second));
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(first));
    active.push_back(joined);
  }
  const int root = tree.add_internal_node();
  for (const int node : active) tree.add_edge(root, node, length(rng));
  tree.root = root;
  tree.validate();
  return tree;
}

Tree permute_tree_taxa(const Tree& tree, const std::vector<std::size_t>& permutation) {
  Tree output;
  for (const auto index : permutation) {
    output.add_taxon(tree.taxon_labels.at(index).value());
  }
  for (std::size_t node = 0; node < tree.adjacency.size(); ++node) {
    if (!tree.is_taxon(static_cast<int>(node))) output.add_internal_node();
  }
  std::vector<int> old_to_new(tree.adjacency.size(), -1);
  for (std::size_t i = 0; i < permutation.size(); ++i) {
    old_to_new[tree.taxon_nodes[permutation[i]]] = output.taxon_node(i);
  }
  int next_internal = static_cast<int>(permutation.size());
  for (std::size_t node = 0; node < tree.adjacency.size(); ++node) {
    if (tree.is_taxon(static_cast<int>(node))) continue;
    old_to_new[node] = next_internal++;
  }
  for (const auto& edge : tree.edges) {
    output.add_edge(old_to_new[edge.u], old_to_new[edge.v], edge.length);
  }
  output.root = old_to_new[tree.root];
  output.validate();
  return output;
}

}  // namespace

void test_consensus() {
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  const auto ab = four_taxon_tree(labels, "ab");
  const auto ac = four_taxon_tree(labels, "ac");
  const auto majority = consensus_tree({ab, ab, ac});
  const auto majority_splits = extract_splits(majority);
  check(majority_splits.size() == 1, "majority consensus split count");
  check((majority_splits[0].mask[0] & 0b0011U) == 0b0011U,
        "majority consensus selects ab|cd");

  ConsensusOptions strict_options;
  strict_options.method = ConsensusOptions::Method::Strict;
  const auto strict = consensus_tree({ab, ab, ac}, {}, strict_options);
  check(extract_splits(strict).empty(), "strict consensus rejects non-unanimous split");

  const auto reordered = four_taxon_tree({"c", "d", "a", "b"}, "ab");
  const auto reordered_consensus = consensus_tree({ab, reordered});
  check(extract_splits(reordered_consensus).size() == 1,
        "consensus reconciles taxon order by label");
}

void test_bootstrap_weights() {
  const auto alignment = make_alignment({"AAAA", "AAAC", "AACC"});
  const auto patterns = compress_patterns(alignment);
  std::mt19937_64 first(42);
  std::mt19937_64 second(42);
  const auto weights_first = bootstrap_weights(patterns, first);
  const auto weights_second = bootstrap_weights(patterns, second);
  check(weights_first == weights_second, "bootstrap weights are seed-deterministic");
  check(near(std::accumulate(weights_first.begin(), weights_first.end(), 0.0), 4.0),
        "bootstrap weights preserve sample size");
}

void test_ensemble_accumulator() {
  expect_throw(
      [] {
        TreeEnsembleAccumulator accumulator;
        (void)accumulator.consensus();
      },
      "empty accumulator consensus");
  expect_throw(
      [] {
        TreeEnsembleAccumulator accumulator;
        (void)accumulator.split_support();
      },
      "empty accumulator split support");

  const std::vector<std::string> labels{"a", "b", "c", "d"};
  const auto ab = four_taxon_tree(labels, "ab");
  const auto ac = four_taxon_tree(labels, "ac");
  TreeEnsembleAccumulator zero_weight;
  zero_weight.add(ab, 0.0);
  zero_weight.add(ac, 0.0);
  expect_throw([&] { (void)zero_weight.consensus(); }, "zero total weight consensus");
  expect_throw([&] { (void)zero_weight.split_support(); }, "zero total weight support");
  expect_throw([&] { zero_weight.add(ab, -1.0); }, "negative accumulator weight");
  expect_throw(
      [&] { zero_weight.add(ab, std::numeric_limits<double>::quiet_NaN()); },
      "NaN accumulator weight");

  TreeEnsembleAccumulator weighted;
  weighted.add(ab, 1.0);
  weighted.add(ab, 2.0);
  weighted.add(ac, 2.0);
  check(weighted.tree_count() == 3, "accumulator tree count");
  check(weighted.taxon_count() == 4, "accumulator taxon count");
  check(near(weighted.total_weight(), 5.0), "accumulator total weight");
  const auto support = weighted.split_support();
  check(support.size() == 2, "accumulator observed split count");
  check(std::any_of(support.begin(), support.end(),
                    [](const Split& split) { return near(split.support, 0.6, 1e-12); }),
        "accumulator weighted split support");
  check(std::any_of(support.begin(), support.end(),
                    [](const Split& split) { return near(split.support, 0.4, 1e-12); }),
        "accumulator minority split support");
  const auto weighted_consensus = weighted.consensus();
  const auto weighted_batch = consensus_tree({ab, ab, ac}, {1.0, 2.0, 2.0});
  check(to_newick(weighted_consensus) == to_newick(weighted_batch),
        "accumulator consensus matches weighted batch consensus");

  ConsensusOptions strict_options;
  strict_options.method = ConsensusOptions::Method::Strict;
  check(extract_splits(weighted.consensus(strict_options)).empty(),
        "accumulator strict consensus rejects non-unanimous split");

  std::mt19937_64 rng(20261228);
  std::uniform_real_distribution<double> weight_distribution(0.1, 2.0);
  for (std::size_t taxa = 4; taxa <= 9; ++taxa) {
    for (int iteration = 0; iteration < 20; ++iteration) {
      std::vector<Tree> trees;
      std::vector<double> weights;
      TreeEnsembleAccumulator accumulator;
      for (int replicate = 0; replicate < 20; ++replicate) {
        auto tree = random_ensemble_tree(taxa, rng);
        if (replicate % 2 == 1) {
          std::vector<std::size_t> permutation(taxa);
          std::iota(permutation.begin(), permutation.end(), 0);
          std::shuffle(permutation.begin(), permutation.end(), rng);
          tree = permute_tree_taxa(tree, permutation);
        }
        const double weight = weight_distribution(rng);
        trees.push_back(tree);
        weights.push_back(weight);
        accumulator.add(tree, weight);
      }
      check(accumulator.tree_count() == trees.size(), "random accumulator tree count");
      check(near(accumulator.total_weight(),
                 std::accumulate(weights.begin(), weights.end(), 0.0)),
            "random accumulator total weight");
      for (const auto method : {ConsensusOptions::Method::Majority,
                                ConsensusOptions::Method::Strict}) {
        ConsensusOptions options;
        options.method = method;
        const auto streamed = accumulator.consensus(options);
        const auto batch = consensus_tree(trees, weights, options);
        check(to_newick(streamed) == to_newick(batch),
              "random accumulator consensus matches batch consensus");
      }
      const auto streamed_support = accumulator.split_support();
      check(!streamed_support.empty(), "random accumulator has split support");
      for (const auto& split : streamed_support) {
        check(split.support >= 0.0 && split.support <= 1.0,
              "random accumulator support is normalized");
      }
    }
  }
}

}  // namespace phylocore_test
