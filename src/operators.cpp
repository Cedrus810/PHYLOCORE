#include "phylocore/operators.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace phylocore {
namespace {

void require_parameter_size(std::size_t expected, std::size_t actual) {
  if (expected != actual) {
    throw Error("branch parameter count mismatch: expected " + std::to_string(expected) +
                ", got " + std::to_string(actual));
  }
}

std::vector<std::pair<std::size_t, std::size_t>> all_taxon_pairs(const Tree& tree) {
  std::vector<std::pair<std::size_t, std::size_t>> pairs;
  const std::size_t count = tree.taxon_count() * (tree.taxon_count() - 1) / 2;
  pairs.reserve(count);
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    for (std::size_t j = i + 1; j < tree.taxon_count(); ++j) {
      pairs.emplace_back(i, j);
    }
  }
  return pairs;
}

}  // namespace

TreePathOperator::TreePathOperator(const Tree& tree)
    : TreePathOperator(tree, all_taxon_pairs(tree)) {}

TreePathOperator::TreePathOperator(
    const Tree& tree, const std::vector<std::pair<std::size_t, std::size_t>>& taxon_pairs)
    : tree_(tree) {
  tree_.validate();
  const std::size_t node_count = tree_.adjacency.size();
  parent_.assign(node_count, -1);
  parent_edge_.assign(node_count, -1);
  depth_.assign(node_count, 0);
  order_.reserve(node_count);
  order_.push_back(tree_.root);
  parent_[tree_.root] = tree_.root;
  for (std::size_t cursor = 0; cursor < order_.size(); ++cursor) {
    const int node = order_[cursor];
    for (const auto& [next, edge_id] : tree_.adjacency[node]) {
      if (next == parent_[node]) continue;
      if (parent_[next] != -1) throw Error("tree contains a cycle");
      parent_[next] = node;
      parent_edge_[next] = edge_id;
      depth_[next] = depth_[node] + 1;
      order_.push_back(next);
    }
  }
  if (order_.size() != node_count) throw Error("tree is disconnected");

  edge_to_parameter_.assign(tree_.edges.size(), -1);
  if (tree_.adjacency[tree_.root].size() == 2 && tree_.taxon_count() > 1) {
    root_edge_active_ = tree_.adjacency[tree_.root][0].second;
    root_edge_dependent_ = tree_.adjacency[tree_.root][1].second;
    edge_to_parameter_[root_edge_dependent_] = -1;
    parameter_count_ = tree_.edges.size() - 1;
  } else {
    parameter_count_ = tree_.edges.size();
  }
  int next_parameter = 0;
  for (std::size_t edge = 0; edge < tree_.edges.size(); ++edge) {
    if (static_cast<int>(edge) == root_edge_dependent_) continue;
    edge_to_parameter_[edge] = next_parameter++;
  }
  if (static_cast<std::size_t>(next_parameter) != parameter_count_) {
    throw Error("failed to construct branch parameter mapping");
  }

  build_lca();
  pair_nodes_.reserve(2 * taxon_pairs.size());
  pair_lca_.reserve(taxon_pairs.size());
  for (const auto& [first_taxon, second_taxon] : taxon_pairs) {
    if (first_taxon >= second_taxon || second_taxon >= tree_.taxon_count()) {
      throw Error("invalid taxon pair for tree path operator");
    }
    const int first = tree_.taxon_nodes[first_taxon];
    const int second = tree_.taxon_nodes[second_taxon];
    pair_nodes_.push_back(first);
    pair_nodes_.push_back(second);
    pair_lca_.push_back(lca(first, second));
  }
}

void TreePathOperator::build_lca() {
  const std::size_t node_count = tree_.adjacency.size();
  std::size_t levels = 1;
  while ((std::size_t{1} << levels) < node_count) ++levels;
  ancestors_.assign(levels, std::vector<int>(node_count, tree_.root));
  ancestors_[0] = parent_;
  for (std::size_t level = 1; level < levels; ++level) {
    for (std::size_t node = 0; node < node_count; ++node) {
      ancestors_[level][node] = ancestors_[level - 1][ancestors_[level - 1][node]];
    }
  }
}

int TreePathOperator::lca(int first, int second) const {
  int a = first;
  int b = second;
  if (depth_[a] < depth_[b]) std::swap(a, b);
  const int difference = depth_[a] - depth_[b];
  for (std::size_t level = 0; level < ancestors_.size(); ++level) {
    if ((difference & (std::size_t{1} << level)) != 0) a = ancestors_[level][a];
  }
  if (a != b) {
    for (std::size_t level = ancestors_.size(); level-- > 0;) {
      if (ancestors_[level][a] != ancestors_[level][b]) {
        a = ancestors_[level][a];
        b = ancestors_[level][b];
      }
    }
    a = parent_[a];
  }
  return a;
}

int TreePathOperator::parameter_for_edge(std::size_t edge) const {
  if (edge >= edge_to_parameter_.size()) throw Error("tree edge index out of range");
  return edge_to_parameter_[edge];
}

std::vector<double> TreePathOperator::initial_parameters() const {
  std::vector<double> result(parameter_count_, 0.0);
  for (std::size_t edge = 0; edge < tree_.edges.size(); ++edge) {
    const int parameter = edge_to_parameter_[edge];
    if (parameter >= 0) result[parameter] += tree_.edges[edge].length;
  }
  if (root_edge_dependent_ >= 0) {
    result[edge_to_parameter_[root_edge_active_]] += tree_.edges[root_edge_dependent_].length;
  }
  return result;
}

std::vector<double> TreePathOperator::expand_parameters(const std::vector<double>& parameters) const {
  require_parameter_size(parameter_count_, parameters.size());
  std::vector<double> result(tree_.edges.size(), 0.0);
  for (std::size_t edge = 0; edge < tree_.edges.size(); ++edge) {
    const int parameter = edge_to_parameter_[edge];
    if (parameter >= 0) result[edge] = parameters[parameter];
  }
  if (root_edge_dependent_ >= 0) {
    const double total = parameters[edge_to_parameter_[root_edge_active_]];
    result[root_edge_active_] = total / 2.0;
    result[root_edge_dependent_] = total / 2.0;
  }
  return result;
}

std::vector<double> TreePathOperator::reduce_gradient(const std::vector<double>& edge_gradient) const {
  if (edge_gradient.size() != tree_.edges.size()) {
    throw Error("edge gradient count does not match tree edge count");
  }
  std::vector<double> result(parameter_count_, 0.0);
  for (std::size_t edge = 0; edge < tree_.edges.size(); ++edge) {
    const int parameter = edge_to_parameter_[edge];
    if (parameter >= 0) result[parameter] += edge_gradient[edge];
  }
  if (root_edge_dependent_ >= 0) {
    // Transpose of expand_parameters, which gives each root edge half the total.
    auto& root_gradient = result[edge_to_parameter_[root_edge_active_]];
    root_gradient = 0.5 * (root_gradient + edge_gradient[root_edge_dependent_]);
  }
  return result;
}

std::vector<double> TreePathOperator::forward(const std::vector<double>& parameters) const {
  const auto lengths = expand_parameters(parameters);
  std::vector<double> height(tree_.adjacency.size(), 0.0);
  for (const int node : order_) {
    if (node == tree_.root) continue;
    height[node] = height[parent_[node]] + lengths[parent_edge_[node]];
  }
  std::vector<double> result;
  result.reserve(pair_count());
  for (std::size_t pair = 0; pair < pair_count(); ++pair) {
    const int first = pair_nodes_[2 * pair];
    const int second = pair_nodes_[2 * pair + 1];
    const int a = pair_lca_[pair];
    result.push_back(height[first] + height[second] - 2.0 * height[a]);
  }
  return result;
}

std::vector<double> TreePathOperator::adjoint(const std::vector<double>& pair_values) const {
  if (pair_values.size() != pair_count()) {
    throw Error("pair value count does not match operator pair count");
  }
  std::vector<double> node_value(tree_.adjacency.size(), 0.0);
  for (std::size_t pair = 0; pair < pair_count(); ++pair) {
    const int first = pair_nodes_[2 * pair];
    const int second = pair_nodes_[2 * pair + 1];
    const int a = pair_lca_[pair];
    const double value = pair_values[pair];
    node_value[first] += value;
    node_value[second] += value;
    node_value[a] -= 2.0 * value;
  }
  std::vector<double> edge_gradient(tree_.edges.size(), 0.0);
  for (auto it = order_.rbegin(); it != order_.rend(); ++it) {
    const int node = *it;
    if (node == tree_.root) continue;
    edge_gradient[parent_edge_[node]] += node_value[node];
    node_value[parent_[node]] += node_value[node];
  }
  return reduce_gradient(edge_gradient);
}

std::vector<double> TreePathOperator::hessian_vector_product(const std::vector<double>&,
                                                              const std::vector<double>& vector) const {
  require_parameter_size(parameter_count_, vector.size());
  return adjoint(forward(vector));
}

std::vector<double> TreePathOperator::normal_matrix(
    const std::vector<double>& pair_weights) const {
  if (pair_weights.size() != pair_count()) {
    throw Error("pair weight count does not match operator pair count");
  }
  // Every edge is identified with the subtree S_v below it. A path crosses the
  // edges above u and v when it joins S_u to S_v (disjoint subtrees), or S_v to
  // the complement of S_u (v inside u). Both totals follow from the weight
  // between subtrees, using additions only so that large weights do not cancel.
  const std::size_t n = tree_.adjacency.size();
  std::vector<double> between(n * n, 0.0);
  for (std::size_t pair = 0; pair < pair_count(); ++pair) {
    const auto first = static_cast<std::size_t>(pair_nodes_[2 * pair]);
    const auto second = static_cast<std::size_t>(pair_nodes_[2 * pair + 1]);
    between[first * n + second] += pair_weights[pair];
    between[second * n + first] += pair_weights[pair];
  }
  std::vector<double> to_node;  // weight from S_v to a single labeled internal node
  for (auto it = order_.rbegin(); it != order_.rend(); ++it) {
    if (*it == tree_.root) continue;
    const double* child = between.data() + static_cast<std::size_t>(*it) * n;
    double* parent = between.data() + static_cast<std::size_t>(parent_[*it]) * n;
    for (std::size_t j = 0; j < n; ++j) parent[j] += child[j];
  }
  bool labeled_internal = false;
  for (const int node : tree_.taxon_nodes) {
    if (tree_.adjacency[node].size() > 1) labeled_internal = true;
  }
  if (labeled_internal) to_node = between;
  for (std::size_t v = 0; v < n; ++v) {
    double* row = between.data() + v * n;
    for (auto it = order_.rbegin(); it != order_.rend(); ++it) {
      if (*it != tree_.root) row[parent_[*it]] += row[*it];
    }
  }

  const std::size_t p = parameter_count_;
  std::vector<double> result(p * p, 0.0);
  std::vector<int> parameter_of(n, -1);
  for (std::size_t v = 0; v < n; ++v) {
    if (parent_edge_[v] >= 0) parameter_of[v] = edge_to_parameter_[parent_edge_[v]];
  }
  std::vector<int> path;
  for (std::size_t v = 0; v < n; ++v) {
    if (parameter_of[v] < 0) continue;
    const double* row = between.data() + v * n;
    double* output = result.data() + static_cast<std::size_t>(parameter_of[v]) * p;
    for (std::size_t u = 0; u < n; ++u) {
      if (parameter_of[u] >= 0) output[parameter_of[u]] = row[u];
    }
    path.clear();
    for (int node = static_cast<int>(v); node != tree_.root; node = parent_[node]) {
      path.push_back(node);
    }
    double outside = 0.0;
    for (auto it = path.rbegin(); it != path.rend(); ++it) {
      const int above = parent_[*it];
      for (const auto& [sibling, edge] : tree_.adjacency[above]) {
        (void)edge;
        if (sibling != *it && sibling != parent_[above]) outside += row[sibling];
      }
      if (labeled_internal) outside += to_node[v * n + static_cast<std::size_t>(above)];
      if (parameter_of[*it] >= 0) output[parameter_of[*it]] = outside;
    }
  }
  // The loop above fills (v, ancestor of v); mirror it to (ancestor, v).
  for (std::size_t v = 0; v < n; ++v) {
    if (parameter_of[v] < 0) continue;
    for (int u = parent_[v]; u != tree_.root; u = parent_[u]) {
      if (parameter_of[u] < 0) continue;
      const auto a = static_cast<std::size_t>(parameter_of[v]);
      const auto b = static_cast<std::size_t>(parameter_of[u]);
      result[b * p + a] = result[a * p + b];
    }
  }
  return result;
}

std::vector<double> TreePathOperator::forward_error_bound(
    const std::vector<double>& parameters) const {
  const auto lengths = expand_parameters(parameters);
  std::vector<double> height(tree_.adjacency.size(), 0.0);
  for (const int node : order_) {
    if (node == tree_.root) continue;
    height[node] = height[parent_[node]] + std::abs(lengths[parent_edge_[node]]);
  }
  std::vector<double> result;
  result.reserve(pair_count());
  for (std::size_t pair = 0; pair < pair_count(); ++pair) {
    const int first = pair_nodes_[2 * pair];
    const int second = pair_nodes_[2 * pair + 1];
    // One rounding per edge on the way from the root, two for the combination.
    const double roundings = static_cast<double>(std::max(depth_[first], depth_[second]) + 2);
    result.push_back(std::numeric_limits<double>::epsilon() * roundings *
                     (height[first] + height[second] + 2.0 * height[pair_lca_[pair]]));
  }
  return result;
}

void TreePathOperator::apply(Tree& tree, const std::vector<double>& parameters) const {
  if (&tree != &tree_) throw Error("cannot apply operator to a different tree instance");
  const auto lengths = expand_parameters(parameters);
  for (std::size_t edge = 0; edge < lengths.size(); ++edge) tree.edges[edge].length = lengths[edge];
}

}  // namespace phylocore
