#include "phylocore/ensemble.hpp"

#include "tree_internal.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace phylocore {
namespace {

bool subset(const std::vector<std::uint64_t>& a, const std::vector<std::uint64_t>& b) {
  for (std::size_t i = 0; i < a.size(); ++i) {
    if ((a[i] & ~b[i]) != 0) return false;
  }
  return true;
}

struct MaskLess {
  bool operator()(const std::vector<std::uint64_t>& a,
                  const std::vector<std::uint64_t>& b) const {
    return std::lexicographical_compare(a.begin(), a.end(), b.begin(), b.end());
  }
};

std::vector<std::pair<std::vector<std::uint64_t>, double>> raw_splits(
    const Tree& tree, const std::vector<int>& taxon_map) {
  const std::size_t n = tree.taxon_count();
  std::vector<int> parent(tree.adjacency.size(), -1);
  std::vector<int> order{tree.root};
  for (std::size_t cursor = 0; cursor < order.size(); ++cursor) {
    const int node = order[cursor];
    for (const auto& [next, edge] : tree.adjacency[node]) {
      (void)edge;
      if (next == parent[node]) continue;
      parent[next] = node;
      order.push_back(next);
    }
  }
  std::vector<std::vector<std::uint64_t>> masks(tree.adjacency.size(),
                                                std::vector<std::uint64_t>((n + 63) / 64, 0));
  for (int node : order) {
    if (tree.is_taxon(node)) {
      const auto local_taxon = static_cast<std::size_t>(tree.taxon_id(node));
      const auto taxon = static_cast<std::size_t>(taxon_map.at(local_taxon));
      masks[node][taxon / 64] |= std::uint64_t{1} << (taxon % 64);
    }
  }
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const int node = *it;
    if (parent[node] == -1) continue;
    for (std::size_t i = 0; i < masks[node].size(); ++i) {
      masks[parent[node]][i] |= masks[node][i];
    }
  }
  std::vector<std::pair<std::vector<std::uint64_t>, double>> result;
  std::map<std::vector<std::uint64_t>, std::size_t, MaskLess> index;
  for (const int node : order) {
    if (parent[node] == -1) continue;
    int parent_edge = -1;
    for (const auto& [neighbor, edge_id] : tree.adjacency[node]) {
      if (neighbor == parent[node]) {
        parent_edge = edge_id;
        break;
      }
    }
    if (parent_edge < 0) throw Error("tree parent edge not found");
    const auto side = popcount(masks[node]);
    if (side < 2 || side > n - 2) continue;
    auto split = canonical_split(masks[node], n);
    const double length = tree.edges[parent_edge].length;
    const auto [it, inserted] = index.emplace(split, result.size());
    if (inserted) {
      result.emplace_back(std::move(split), length);
    } else {
      // Both edges at a degree-2 node induce the same split.
      result[it->second].second += length;
    }
  }
  return result;
}

}  // namespace

std::vector<double> terminal_branch_lengths(const Tree& tree) {
  std::vector<double> result(tree.taxon_count(), 0.0);
  for (std::size_t taxon = 0; taxon < tree.taxon_count(); ++taxon) {
    for (const auto& [neighbor, first_edge] : tree.adjacency[tree.taxon_node(taxon)]) {
      int node = neighbor;
      int edge = first_edge;
      result[taxon] += tree.edges[edge].length;
      // With two taxa the whole path is one branch, so each taxon keeps its own edge.
      while (tree.taxon_count() > 2 && !tree.is_taxon(node) && tree.adjacency[node].size() == 2) {
        const auto& links = tree.adjacency[node];
        const auto [next, next_edge] = links[0].second == edge ? links[1] : links[0];
        result[taxon] += tree.edges[next_edge].length;
        node = next;
        edge = next_edge;
      }
    }
  }
  return result;
}

std::vector<Split> extract_splits(const Tree& tree) {
  tree.validate();
  std::vector<int> identity(tree.taxon_count());
  std::iota(identity.begin(), identity.end(), 0);
  std::vector<Split> result;
  for (const auto& [mask, length] : raw_splits(tree, identity)) {
    result.push_back({mask, 1.0, length});
  }
  return result;
}

void TreeEnsembleAccumulator::add(const Tree& tree, double weight) {
  tree.validate();
  if (!std::isfinite(weight) || weight < 0.0) {
    throw Error("invalid consensus tree weight");
  }

  std::vector<std::string> canonical_labels;
  std::map<std::string, std::size_t> canonical_index;
  if (initialized_) {
    canonical_labels = labels_;
    canonical_index = label_index_;
  } else {
    canonical_labels.reserve(tree.taxon_count());
    for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
      canonical_labels.push_back(tree.taxon_labels[i].value());
      canonical_index.emplace(canonical_labels.back(), i);
    }
  }

  if (tree.taxon_count() != canonical_labels.size()) {
    throw Error("consensus trees have different taxon counts");
  }
  std::vector<int> taxon_map(tree.taxon_count());
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    const auto it = canonical_index.find(tree.taxon_labels[i].value());
    if (it == canonical_index.end()) {
      throw Error("consensus trees must contain the same taxon labels");
    }
    taxon_map[i] = static_cast<int>(it->second);
  }

  const auto splits = raw_splits(tree, taxon_map);
  if (!initialized_) {
    initialized_ = true;
    taxon_count_ = tree.taxon_count();
    labels_ = std::move(canonical_labels);
    label_index_ = std::move(canonical_index);
    terminal_sum_.assign(taxon_count_, 0.0);
  }

  for (const auto& [mask, length] : splits) {
    auto& entry = counts_[mask];
    entry.first += weight;
    entry.second += weight * length;
  }
  const auto terminal = terminal_branch_lengths(tree);
  for (std::size_t i = 0; i < terminal.size(); ++i) {
    terminal_sum_[taxon_map[i]] += weight * terminal[i];
  }
  total_weight_ += weight;
  ++tree_count_;
}

std::vector<Split> TreeEnsembleAccumulator::split_support() const {
  if (!initialized_ || tree_count_ == 0) {
    throw Error("cannot inspect an empty tree ensemble");
  }
  if (!(total_weight_ > 0.0)) {
    throw Error("consensus tree weights sum to zero");
  }

  std::vector<Split> result;
  result.reserve(counts_.size());
  for (const auto& [mask, value] : counts_) {
    auto oriented = mask;
    if (contains(oriented, 0)) oriented = complement(oriented, taxon_count_);
    const double support = value.first / total_weight_;
    const double mean_length = value.first > 0.0 ? value.second / value.first : 0.0;
    result.push_back({std::move(oriented), support, mean_length});
  }
  std::sort(result.begin(), result.end(), [](const Split& a, const Split& b) {
    const auto pa = popcount(a.mask);
    const auto pb = popcount(b.mask);
    return pa != pb ? pa < pb : a.mask < b.mask;
  });
  return result;
}

Tree TreeEnsembleAccumulator::consensus(ConsensusOptions options) const {
  if (!initialized_ || tree_count_ == 0) {
    throw Error("cannot compute consensus of an empty ensemble");
  }
  const auto all_splits = split_support();
  std::vector<Split> selected;
  for (const auto& split : all_splits) {
    const bool take = options.method == ConsensusOptions::Method::Strict
        ? split.support >= 1.0 - 1e-12
        : split.support > 0.5;
    if (take) selected.push_back(split);
  }

  Tree result;
  for (const auto& label : labels_) result.add_taxon(label);
  if (taxon_count_ == 1) {
    result.root = 0;
    result.validate();
    return result;
  }
  const int root = result.add_internal_node();
  result.root = root;
  std::vector<int> clade_nodes;
  clade_nodes.reserve(selected.size());
  for (const auto& split : selected) {
    (void)split;
    clade_nodes.push_back(result.add_internal_node());
  }

  for (std::size_t i = 0; i < selected.size(); ++i) {
    int parent = root;
    std::size_t parent_size = taxon_count_ + 1;
    for (std::size_t j = 0; j < selected.size(); ++j) {
      if (i == j) continue;
      const auto size = popcount(selected[j].mask);
      if (size > popcount(selected[i].mask) && size < parent_size &&
          subset(selected[i].mask, selected[j].mask)) {
        parent = clade_nodes[j];
        parent_size = size;
      }
    }
    result.add_edge(parent, clade_nodes[i], selected[i].mean_length);
  }
  for (std::size_t taxon = 0; taxon < taxon_count_; ++taxon) {
    int parent = root;
    std::size_t parent_size = taxon_count_ + 1;
    for (std::size_t j = 0; j < selected.size(); ++j) {
      const auto size = popcount(selected[j].mask);
      if (size < parent_size && contains(selected[j].mask, taxon)) {
        parent = clade_nodes[j];
        parent_size = size;
      }
    }
    result.add_edge(parent, result.taxon_node(taxon),
                    terminal_sum_[taxon] / total_weight_);
  }
  result.validate();
  return result;
}

Tree consensus_tree(const std::vector<Tree>& trees,
                    const std::vector<double>& weights,
                    ConsensusOptions options) {
  if (trees.empty()) throw Error("cannot compute consensus of an empty ensemble");
  if (!weights.empty() && weights.size() != trees.size()) {
    throw Error("consensus weight count does not match tree count");
  }
  TreeEnsembleAccumulator accumulator;
  for (std::size_t i = 0; i < trees.size(); ++i) {
    accumulator.add(trees[i], weights.empty() ? 1.0 : weights[i]);
  }
  return accumulator.consensus(options);
}

}  // namespace phylocore
