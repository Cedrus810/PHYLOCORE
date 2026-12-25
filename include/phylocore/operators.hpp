#pragma once

#include "phylocore/types.hpp"

#include <utility>
#include <vector>

namespace phylocore {

class TreePathOperator {
 public:
  explicit TreePathOperator(const Tree& tree);
  TreePathOperator(const Tree& tree,
                   const std::vector<std::pair<std::size_t, std::size_t>>& taxon_pairs);

  std::size_t pair_count() const { return pair_nodes_.size() / 2; }
  std::size_t parameter_count() const { return parameter_count_; }
  std::size_t edge_count() const { return tree_.edges.size(); }
  int parameter_for_edge(std::size_t edge) const;

  std::vector<double> initial_parameters() const;
  std::vector<double> expand_parameters(const std::vector<double>& parameters) const;
  std::vector<double> reduce_gradient(const std::vector<double>& edge_gradient) const;

  std::vector<double> forward(const std::vector<double>& parameters) const;
  std::vector<double> adjoint(const std::vector<double>& pair_values) const;
  std::vector<double> hessian_vector_product(const std::vector<double>& parameters,
                                              const std::vector<double>& vector) const;

  // Dense A^T diag(pair_weights) A in row-major order, parameter_count() squared.
  std::vector<double> normal_matrix(const std::vector<double>& pair_weights) const;

  // Upper bound on the rounding error of each component of forward(parameters).
  // Paths are differences of root distances, so this can greatly exceed the
  // relative precision of a short path deep in the tree.
  std::vector<double> forward_error_bound(const std::vector<double>& parameters) const;

  void apply(Tree& tree, const std::vector<double>& parameters) const;

 private:
  void build_lca();
  int lca(int first, int second) const;

  const Tree& tree_;
  std::size_t parameter_count_ = 0;
  std::vector<int> edge_to_parameter_;
  std::vector<int> parent_;
  std::vector<int> parent_edge_;
  std::vector<int> depth_;
  std::vector<int> order_;
  std::vector<std::vector<int>> ancestors_;
  std::vector<int> pair_nodes_;
  std::vector<int> pair_lca_;
  int root_edge_active_ = -1;
  int root_edge_dependent_ = -1;
};

}  // namespace phylocore
