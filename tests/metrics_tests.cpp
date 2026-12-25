#include "test_framework.hpp"
#include "tests.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <random>
#include <vector>

namespace phylocore_test {
namespace {

Tree random_metric_tree(std::size_t taxon_count, std::mt19937_64& rng) {
  Tree tree;
  std::vector<int> active;
  for (std::size_t i = 0; i < taxon_count; ++i) {
    active.push_back(tree.add_taxon("t" + std::to_string(i)));
  }
  std::uniform_real_distribution<double> length(-0.2, 2.0);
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

Tree permute_metric_tree(const Tree& tree, const std::vector<std::size_t>& permutation) {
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

void set_terminal_length(Tree& tree, std::size_t taxon, double length) {
  const int node = tree.taxon_node(taxon);
  for (const auto& [neighbor, edge] : tree.adjacency[node]) {
    (void)neighbor;
    tree.edges[edge].length = length;
    return;
  }
}

Tree star_tree(std::size_t taxon_count) {
  Tree tree;
  for (std::size_t i = 0; i < taxon_count; ++i) {
    tree.add_taxon(std::string(1, static_cast<char>('a' + i)));
  }
  const int root = tree.add_internal_node();
  for (std::size_t i = 0; i < taxon_count; ++i) {
    tree.add_edge(root, tree.taxon_node(i), 1.0);
  }
  tree.root = root;
  tree.validate();
  return tree;
}

}  // namespace

void test_tree_distance_metrics() {
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  const auto ab = four_taxon_tree(labels, "ab");
  const auto ac = four_taxon_tree(labels, "ac");

  const auto identical = rf_distance(ab, ab);
  check(near(identical.distance, 0.0), "RF identity distance");
  check(near(identical.normalized_distance, 0.0), "RF identity normalized distance");
  check(identical.shared_splits == 1 && identical.total_splits == 1,
        "RF identity split counts");

  const auto different = rf_distance(ab, ac);
  check(near(different.distance, 2.0), "RF different 4-taxon topologies");
  check(near(different.normalized_distance, 1.0), "RF normalized different topologies");
  check(different.shared_splits == 0 && different.total_splits == 2,
        "RF different split counts");

  const auto reordered = four_taxon_tree({"c", "d", "a", "b"}, "ab");
  check(near(rf_distance(ab, reordered).distance, 0.0),
        "RF is invariant under taxon label reordering");

  auto changed_length = ab;
  set_terminal_length(changed_length, 0, 0.5);
  const auto weighted_length = weighted_rf_distance(ab, changed_length);
  check(near(weighted_length.distance, 0.5, 1e-12),
        "weighted RF includes terminal branch lengths");
  check(near(weighted_length.normalized_distance, 0.5 / 11.5, 1e-12),
        "weighted RF normalization uses total absolute branch length");
  check(near(weighted_rf_distance(ab, ab).distance, 0.0),
        "weighted RF identity distance");

  const auto weighted_topology = weighted_rf_distance(ab, ac);
  check(near(weighted_topology.distance, 4.0, 1e-12),
        "weighted RF different topologies uses unique internal branch lengths");
  check(near(weighted_topology.normalized_distance, 4.0 / 12.0, 1e-12),
        "weighted RF topology normalization");

  const auto star = star_tree(4);
  const auto star_rf = rf_distance(star, ab);
  check(near(star_rf.distance, 1.0), "RF handles multifurcating tree");
  check(near(star_rf.normalized_distance, 1.0), "RF multifurcating normalization");
  const auto star_weighted = weighted_rf_distance(star, ab);
  check(near(star_weighted.distance, 2.0, 1e-12),
        "weighted RF handles multifurcating tree");
  check(near(star_weighted.normalized_distance, 0.2, 1e-12),
        "weighted RF multifurcating normalization");

  const auto matrix = tree_distance_matrix({ab, ac, reordered},
                                           TreeDistanceMetric::RobinsonFoulds);
  check(matrix.size() == 3, "tree distance matrix size");
  check(near(matrix(0, 1), 2.0) && near(matrix(1, 0), 2.0),
        "tree distance matrix symmetry");
  check(near(matrix(0, 2), 0.0), "tree distance matrix label reordering");
  const auto normalized = tree_distance_matrix({ab, ac},
                                               TreeDistanceMetric::RobinsonFoulds,
                                               true);
  check(near(normalized(0, 1), 1.0), "normalized tree distance matrix");
}

void test_property_tree_distance() {
  std::mt19937_64 rng(20261229);
  for (std::size_t taxa = 4; taxa <= 9; ++taxa) {
    for (int iteration = 0; iteration < 20; ++iteration) {
      const auto first = random_metric_tree(taxa, rng);
      const auto second = random_metric_tree(taxa, rng);
      for (const auto metric : {TreeDistanceMetric::RobinsonFoulds,
                                TreeDistanceMetric::WeightedRobinsonFoulds}) {
        const auto forward = tree_distance(first, second, metric);
        const auto reverse = tree_distance(second, first, metric);
        check(near(forward.distance, reverse.distance, 1e-12),
              "tree distance is symmetric");
        check(near(forward.normalized_distance, reverse.normalized_distance, 1e-12),
              "normalized tree distance is symmetric");
        check(near(tree_distance(first, first, metric).distance, 0.0, 1e-12),
              "tree distance identity");
        check(forward.normalized_distance >= 0.0 && forward.normalized_distance <= 1.0,
              "normalized tree distance is in [0, 1]");
      }

      std::vector<std::size_t> permutation(taxa);
      std::iota(permutation.begin(), permutation.end(), 0);
      std::shuffle(permutation.begin(), permutation.end(), rng);
      const auto reordered = permute_metric_tree(first, permutation);
      check(near(rf_distance(first, reordered).distance, 0.0, 1e-12),
            "random RF label permutation invariance");
      check(near(weighted_rf_distance(first, reordered).distance, 0.0, 1e-12),
            "random weighted RF label permutation invariance");
    }
  }
}

void test_degree_two_root_lengths() {
  TempDir temp;
  const auto parse = [&](const std::string& text) {
    const auto path = temp.path / "tree.nwk";
    std::ofstream(path) << text;
    return read_newick(path);
  };
  const auto unrooted = parse("(a:1,b:2,(c:3,d:4):2);");
  const auto rooted_inside = parse("((a:1,b:2):0.5,(c:3,d:4):1.5);");
  const auto rooted_on_leaf = parse("(a:0.25,(b:2,(c:3,d:4):2):0.75);");

  for (const auto& rooted : {rooted_inside, rooted_on_leaf}) {
    check(near(weighted_rf_distance(unrooted, rooted).distance, 0.0),
          "weighted RF ignores the position of a degree-2 root");
    const auto splits = extract_splits(rooted);
    check(splits.size() == 1 && near(splits.front().mean_length, 2.0),
          "split length spans both edges of a degree-2 root");
    const auto consensus = consensus_tree({rooted});
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t j = i + 1; j < 4; ++j) {
        check(near(path_length(consensus, consensus.taxon_node(i), consensus.taxon_node(j)),
                   path_length(unrooted, unrooted.taxon_node(i), unrooted.taxon_node(j))),
              "consensus of a rooted tree preserves path lengths");
      }
    }
  }

  const auto pair_consensus = consensus_tree({parse("(a:1,b:2);")});
  check(near(path_length(pair_consensus, pair_consensus.taxon_node(0),
                         pair_consensus.taxon_node(1)), 3.0),
        "two-taxon consensus preserves path length");
}

}  // namespace phylocore_test
