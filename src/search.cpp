#include "phylocore/search.hpp"

#include "dense_cholesky.hpp"
#include "fit_internal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <utility>

namespace phylocore {
namespace {

bool is_suppressed(const Tree& tree, int node) {
  return !tree.is_taxon(node) && tree.adjacency[node].size() == 2;
}

// Edge IDs at `node` other than `excluded`, in adjacency order.
std::array<int, 2> other_edges(const Tree& tree, int node, int excluded) {
  std::array<int, 2> result{-1, -1};
  std::size_t count = 0;
  for (const auto& [neighbor, edge] : tree.adjacency[node]) {
    (void)neighbor;
    if (edge != excluded) result[count++] = edge;
  }
  return result;
}

bool is_nni_edge(const Tree& tree, const TreeEdge& edge) {
  return !tree.is_taxon(edge.u) && !tree.is_taxon(edge.v) &&
         tree.adjacency[edge.u].size() == 3 && tree.adjacency[edge.v].size() == 3;
}

int neighbor_across(const Tree& tree, int edge, int endpoint) {
  const auto& current = tree.edges[static_cast<std::size_t>(edge)];
  return current.u == endpoint ? current.v : current.u;
}

void label_component(const Tree& tree, int start, int excluded_edge, int blocked_endpoint,
                     int label, std::vector<int>& labels) {
  std::vector<int> stack{start};
  labels[static_cast<std::size_t>(start)] = label;
  while (!stack.empty()) {
    const int node = stack.back();
    stack.pop_back();
    for (const auto& [neighbor, edge] : tree.adjacency[static_cast<std::size_t>(node)]) {
      if (edge == excluded_edge || neighbor == blocked_endpoint ||
          labels[static_cast<std::size_t>(neighbor)] >= 0) {
        continue;
      }
      labels[static_cast<std::size_t>(neighbor)] = label;
      stack.push_back(neighbor);
    }
  }
}

// Change of the central-edge path coefficient for every observed taxon pair.
std::vector<double> central_edge_delta(const Tree& tree, const NniMove& move,
                                       const detail::FitObservations& observations) {
  const auto& edge = tree.edges[static_cast<std::size_t>(move.edge)];
  std::vector<int> branch(tree.adjacency.size(), -1);
  const auto edges_u = other_edges(tree, edge.u, move.edge);
  const auto edges_v = other_edges(tree, edge.v, move.edge);
  label_component(tree, neighbor_across(tree, edges_u[0], edge.u), move.edge, edge.u, 0, branch);
  label_component(tree, neighbor_across(tree, edges_u[1], edge.u), move.edge, edge.u, 1, branch);
  label_component(tree, neighbor_across(tree, edges_v[0], edge.v), move.edge, edge.v, 2, branch);
  label_component(tree, neighbor_across(tree, edges_v[1], edge.v), move.edge, edge.v, 3, branch);
  const int from_v = 2 + move.swap;
  std::vector<int> old_side(tree.taxon_count());
  std::vector<int> new_side(tree.taxon_count());
  for (std::size_t taxon = 0; taxon < tree.taxon_count(); ++taxon) {
    const int label = branch[static_cast<std::size_t>(tree.taxon_node(taxon))];
    old_side[taxon] = label < 2 ? 0 : 1;
    new_side[taxon] = label == 1 || label == from_v ? 1 - old_side[taxon] : old_side[taxon];
  }
  std::vector<double> delta(observations.pairs.size(), 0.0);
  for (std::size_t i = 0; i < observations.pairs.size(); ++i) {
    const auto [first, second] = observations.pairs[i];
    const int before = old_side[first] != old_side[second] ? 1 : 0;
    const int after = new_side[first] != new_side[second] ? 1 : 0;
    delta[i] = static_cast<double>(after - before);
  }
  return delta;
}

double dot_product(const std::vector<double>& first, const std::vector<double>& second) {
  double result = 0.0;
  for (std::size_t i = 0; i < first.size(); ++i) result += first[i] * second[i];
  return result;
}

class IncrementalNniScorer {
 public:
  IncrementalNniScorer(const Tree& tree,
                       const DistanceMatrix& distances,
                       const std::vector<std::string>& distance_labels,
                       const FitOptions& options,
                       const FitResult& fit)
      : tree_(tree),
        options_(options),
        observations_(detail::collect_fit_observations(tree, distances, distance_labels, options)),
        op_(tree, observations_.pairs),
        parameters_(fit.parameters),
        current_sum_squares_(fit.sum_squares) {
    usable_ = options_.nonnegative && fit.converged &&
              parameters_.size() == op_.parameter_count();
    for (const double value : parameters_) {
      if (!std::isfinite(value) || value < 0.0) usable_ = false;
    }
    if (!usable_) return;

    double data_scale_squared = 0.0;
    for (std::size_t i = 0; i < observations_.value.size(); ++i) {
      data_scale_squared += observations_.weight[i] * observations_.value[i] *
                            observations_.value[i];
    }
    data_scale_ = std::sqrt(data_scale_squared);
    free_.resize(parameters_.size());
    std::vector<std::size_t> free_indices;
    for (std::size_t i = 0; i < parameters_.size(); ++i) {
      free_[i] = parameters_[i] > 0.0;
      if (free_[i]) free_indices.push_back(i);
    }
    const auto normal = op_.normal_matrix(observations_.weight);
    factor_ = std::make_unique<SubmatrixCholesky>(normal, parameters_.size(),
                                                  std::move(free_indices));
    usable_ = factor_->full_rank();
    if (!usable_) return;

    std::vector<double> weighted_observed(observations_.value.size());
    for (std::size_t i = 0; i < weighted_observed.size(); ++i) {
      weighted_observed[i] = observations_.weight[i] * observations_.value[i];
    }
    const auto rhs = op_.adjoint(weighted_observed);
    std::vector<std::size_t> all_indices(parameters_.size());
    for (std::size_t i = 0; i < all_indices.size(); ++i) all_indices[i] = i;
    unconstrained_factor_ = std::make_unique<SubmatrixCholesky>(
        normal, parameters_.size(), std::move(all_indices));
    unconstrained_usable_ = unconstrained_factor_->full_rank();
    if (!unconstrained_usable_) return;
    unconstrained_parameters_ = unconstrained_factor_->solve(rhs);
  }

  bool usable() const { return usable_; }

  struct Result {
    bool pruned = false;
    double sum_squares = 0.0;
  };

  std::optional<Result> score(const NniMove& move, double cutoff) {
    if (!usable_) return std::nullopt;
    const int central = op_.parameter_for_edge(static_cast<std::size_t>(move.edge));
    if (central < 0) return std::nullopt;
    const auto delta = central_edge_delta(tree_, move, observations_);
    std::vector<double> weighted_delta(delta.size());
    double h = 0.0;
    double k = 0.0;
    for (std::size_t i = 0; i < delta.size(); ++i) {
      weighted_delta[i] = observations_.weight[i] * delta[i];
      h += observations_.weight[i] * delta[i] * delta[i];
      k += weighted_delta[i] * observations_.value[i];
    }
    if (h == 0.0) return Result{false, current_sum_squares_};

    const auto g = op_.adjoint(weighted_delta);
    std::optional<std::vector<double>> candidate;
    if (free_[static_cast<std::size_t>(central)]) {
      candidate = updated_solution(*factor_, central, g, h, k, parameters_);
    } else {
      candidate = parameters_;
    }
    if (candidate) {
      bool feasible = true;
      for (const double value : *candidate) {
        if (!std::isfinite(value) || value < 0.0) feasible = false;
      }
      if (feasible) {
        const double central_length = (*candidate)[static_cast<std::size_t>(central)];
        const auto prediction = op_.forward(*candidate);
        std::vector<double> weighted_residual(observations_.value.size());
        double sum_squares = 0.0;
        for (std::size_t i = 0; i < observations_.value.size(); ++i) {
          const double value = prediction[i] + delta[i] * central_length -
                               observations_.value[i];
          weighted_residual[i] = observations_.weight[i] * value;
          sum_squares += observations_.weight[i] * value * value;
        }
        auto gradient = op_.adjoint(weighted_residual);
        double central_correction = 0.0;
        for (std::size_t i = 0; i < delta.size(); ++i) {
          central_correction += delta[i] * weighted_residual[i];
        }
        gradient[static_cast<std::size_t>(central)] += central_correction;
        const double tolerance =
            10.0 * options_.kkt_tolerance * std::max(1.0, data_scale_);
        bool kkt = std::isfinite(sum_squares);
        for (std::size_t i = 0; i < gradient.size() && kkt; ++i) {
          kkt = free_[i] ? std::abs(gradient[i]) <= tolerance
                         : gradient[i] >= -tolerance;
        }
        if (kkt) return Result{false, sum_squares};
      }
    }

    if (unconstrained_usable_) {
      const auto lower_bound_solution =
          updated_solution(*unconstrained_factor_, central, g, h, k,
                           unconstrained_parameters_);
      if (lower_bound_solution) {
        const double central_length =
            (*lower_bound_solution)[static_cast<std::size_t>(central)];
        const auto prediction = op_.forward(*lower_bound_solution);
        std::vector<double> weighted_residual(prediction.size());
        double objective = 0.0;
        for (std::size_t i = 0; i < prediction.size(); ++i) {
          const double value = prediction[i] + delta[i] * central_length -
                               observations_.value[i];
          weighted_residual[i] = observations_.weight[i] * value;
          objective += observations_.weight[i] * value * value;
        }
        auto gradient = op_.adjoint(weighted_residual);
        double central_correction = 0.0;
        for (std::size_t i = 0; i < delta.size(); ++i) {
          central_correction += delta[i] * weighted_residual[i];
        }
        gradient[static_cast<std::size_t>(central)] += central_correction;
        const auto gap_vector =
            updated_inverse_action(*unconstrained_factor_, central, g, h, gradient);
        if (gap_vector) {
          const double gap = 0.5 * dot_product(gradient, *gap_vector);
          const double scale =
              std::max({1.0, std::abs(objective), std::abs(gap), std::abs(cutoff)});
          const double rounding = 1e-9 * scale;
          // `objective` is SSQ, while `gap` is for the half-SSQ quadratic.
          const double lower_bound = objective - 2.0 * std::max(0.0, gap) - rounding;
          if (std::isfinite(lower_bound) && lower_bound >= cutoff) {
            return Result{true, 0.0};
          }
        }
      }
    }
    return std::nullopt;
  }

 private:
  static std::optional<std::vector<double>> updated_solution(
      const SubmatrixCholesky& factor,
      int central,
      const std::vector<double>& g,
      double h,
      double k,
      const std::vector<double>& current) {
    const auto z = factor.solve(g);
    std::vector<double> unit(current.size(), 0.0);
    unit[static_cast<std::size_t>(central)] = 1.0;
    const auto inverse_column = factor.solve(unit);
    const double m00 = dot_product(g, z) - h;
    const double m01 = 1.0 + z[static_cast<std::size_t>(central)];
    const double m11 = inverse_column[static_cast<std::size_t>(central)];
    const double determinant = m00 * m11 - m01 * m01;
    const double determinant_scale =
        std::max({std::abs(m00 * m11), std::abs(m01 * m01), 1.0});
    if (!std::isfinite(determinant) ||
        std::abs(determinant) <=
            32.0 * std::numeric_limits<double>::epsilon() * determinant_scale) {
      return std::nullopt;
    }
    const double r0 = dot_product(g, current);
    const double r1 = current[static_cast<std::size_t>(central)];
    const double s0 = z[static_cast<std::size_t>(central)];
    const double s1 = inverse_column[static_cast<std::size_t>(central)];
    const double t0 = -r0 - k * s0;
    const double t1 = -r1 - k * s1;
    const double a0 = (t0 * m11 - m01 * t1) / determinant;
    const double a1 = (m00 * t1 - m01 * t0) / determinant;
    auto result = current;
    for (std::size_t i = 0; i < result.size(); ++i) {
      result[i] += z[i] * a0 + inverse_column[i] * (k + a1);
    }
    return result;
  }

  static std::optional<std::vector<double>> updated_inverse_action(
      const SubmatrixCholesky& factor,
      int central,
      const std::vector<double>& update_g,
      double h,
      const std::vector<double>& rhs) {
    auto z_rhs = factor.solve(rhs);
    const auto z_update = factor.solve(update_g);
    std::vector<double> unit(rhs.size(), 0.0);
    unit[static_cast<std::size_t>(central)] = 1.0;
    const auto inverse_column = factor.solve(unit);
    const double m00 = dot_product(update_g, z_update) - h;
    const double m01 = 1.0 + z_update[static_cast<std::size_t>(central)];
    const double m11 = inverse_column[static_cast<std::size_t>(central)];
    const double determinant = m00 * m11 - m01 * m01;
    const double determinant_scale =
        std::max({std::abs(m00 * m11), std::abs(m01 * m01), 1.0});
    if (!std::isfinite(determinant) ||
        std::abs(determinant) <=
            32.0 * std::numeric_limits<double>::epsilon() * determinant_scale) {
      return std::nullopt;
    }
    const double r0 = dot_product(update_g, z_rhs);
    const double r1 = z_rhs[static_cast<std::size_t>(central)];
    const double a0 = (r0 * m11 - m01 * r1) / determinant;
    const double a1 = (m00 * r1 - m01 * r0) / determinant;
    for (std::size_t i = 0; i < z_rhs.size(); ++i) {
      z_rhs[i] -= z_update[i] * a0 + inverse_column[i] * a1;
    }
    return z_rhs;
  }

  const Tree& tree_;
  FitOptions options_;
  detail::FitObservations observations_;
  TreePathOperator op_;
  std::vector<double> parameters_;
  std::vector<bool> free_;
  std::unique_ptr<SubmatrixCholesky> factor_;
  std::unique_ptr<SubmatrixCholesky> unconstrained_factor_;
  std::vector<double> unconstrained_parameters_;
  double data_scale_ = 0.0;
  double current_sum_squares_ = 0.0;
  bool usable_ = false;
  bool unconstrained_usable_ = false;
};

}  // namespace

Tree unroot(const Tree& tree) {
  tree.validate();
  if (tree.taxon_count() < 3) return tree;

  Tree result;
  for (const auto& label : tree.taxon_labels) result.add_taxon(label.value());
  std::vector<int> new_id(tree.adjacency.size(), -1);
  for (std::size_t taxon = 0; taxon < tree.taxon_count(); ++taxon) {
    new_id[tree.taxon_node(taxon)] = result.taxon_node(taxon);
  }
  for (std::size_t node = 0; node < tree.adjacency.size(); ++node) {
    const int id = static_cast<int>(node);
    if (!tree.is_taxon(id) && !is_suppressed(tree, id)) new_id[node] = result.add_internal_node();
  }

  for (std::size_t start = 0; start < tree.adjacency.size(); ++start) {
    if (new_id[start] < 0) continue;
    for (const auto& [neighbor, first_edge] : tree.adjacency[start]) {
      int node = neighbor;
      int edge = first_edge;
      double length = tree.edges[edge].length;
      while (is_suppressed(tree, node)) {
        const auto& links = tree.adjacency[node];
        const auto [next, next_edge] = links[0].second == edge ? links[1] : links[0];
        length += tree.edges[next_edge].length;
        node = next;
        edge = next_edge;
      }
      if (new_id[start] < new_id[node]) result.add_edge(new_id[start], new_id[node], length);
    }
  }

  result.root = new_id[tree.root];
  if (result.root < 0) {
    // Prefer an unlabeled node; taxa have the lowest IDs, so take the last node.
    result.root = static_cast<int>(result.adjacency.size()) - 1;
  }
  result.validate();
  return result;
}

std::vector<NniMove> nni_moves(const Tree& tree) {
  std::vector<NniMove> result;
  for (std::size_t edge = 0; edge < tree.edges.size(); ++edge) {
    if (!is_nni_edge(tree, tree.edges[edge])) continue;
    result.push_back({static_cast<int>(edge), 0});
    result.push_back({static_cast<int>(edge), 1});
  }
  return result;
}

Tree apply_nni(const Tree& tree, const NniMove& move) {
  if (move.edge < 0 || static_cast<std::size_t>(move.edge) >= tree.edges.size() ||
      (move.swap != 0 && move.swap != 1) || !is_nni_edge(tree, tree.edges[move.edge])) {
    throw Error("invalid nearest-neighbor interchange");
  }
  Tree result = tree;
  const auto [u, v, length] = tree.edges[move.edge];
  (void)length;
  const int from_u = other_edges(tree, u, move.edge)[1];
  const int from_v = other_edges(tree, v, move.edge)[static_cast<std::size_t>(move.swap)];
  const auto reattach = [&](int edge, int old_end, int new_end) {
    auto& target = result.edges[edge];
    (target.u == old_end ? target.u : target.v) = new_end;
  };
  reattach(from_u, u, v);
  reattach(from_v, v, u);
  for (auto& links : result.adjacency) links.clear();
  for (std::size_t edge = 0; edge < result.edges.size(); ++edge) {
    const auto& current = result.edges[edge];
    result.adjacency[current.u].emplace_back(current.v, static_cast<int>(edge));
    result.adjacency[current.v].emplace_back(current.u, static_cast<int>(edge));
  }
  return result;
}

namespace {

NniSearchResult nni_search_impl(const Tree& start,
                                const DistanceMatrix& distances,
                                const std::vector<std::string>& distance_labels,
                                const FitOptions& options,
                                std::size_t max_moves,
                                bool incremental) {
  NniSearchResult result;
  result.tree = unroot(start);
  result.fit = fit_branches(result.tree, distances, distance_labels, options);
  result.initial_sum_squares = result.fit.sum_squares;
  result.evaluated_trees = 1;
  // Differences below the rounding error of the objective are not improvements.
  const double resolution = std::numeric_limits<double>::epsilon() *
                            static_cast<double>(result.tree.edges.size()) *
                            result.fit.total_sum_squares;

  for (;;) {
    Tree best_tree;
    FitResult best_fit;
    best_fit.sum_squares = result.fit.sum_squares - resolution;
    NniMove best_move;
    bool best_incremental = false;
    bool improved = false;
    const auto moves = nni_moves(result.tree);
    const auto exact_score = [&](const NniMove& move) {
      auto candidate = apply_nni(result.tree, move);
      auto fit = fit_branches(candidate, distances, distance_labels, options);
      if (fit.sum_squares < best_fit.sum_squares) {
        best_tree = std::move(candidate);
        best_fit = std::move(fit);
        best_move = move;
        best_incremental = false;
        improved = true;
      }
    };

    std::unique_ptr<IncrementalNniScorer> scorer;
    if (incremental && options.nonnegative) {
      scorer = std::make_unique<IncrementalNniScorer>(
          result.tree, distances, distance_labels, options, result.fit);
    }
    const bool use_incremental = scorer && scorer->usable();
    for (const auto& move : moves) {
      ++result.evaluated_trees;
      if (use_incremental) {
        const auto score = scorer->score(move, best_fit.sum_squares);
        if (score) {
          if (score->pruned) {
            ++result.pruned_trees;
            continue;
          }
          ++result.incremental_scores;
          if (score->sum_squares < best_fit.sum_squares) {
            best_fit.sum_squares = score->sum_squares;
            best_move = move;
            best_incremental = true;
            improved = true;
          }
          continue;
        }
        ++result.exact_fallbacks;
      }
      exact_score(move);
    }
    if (!improved) {
      result.local_optimum = true;
      return result;
    }
    if (result.accepted_moves == max_moves) return result;
    if (best_incremental) {
      auto candidate = apply_nni(result.tree, best_move);
      auto fit = fit_branches(candidate, distances, distance_labels, options);
      const double score_tolerance =
          1e-10 * std::max(1.0, std::abs(best_fit.sum_squares));
      if (fit.sum_squares < result.fit.sum_squares - resolution &&
          std::abs(fit.sum_squares - best_fit.sum_squares) <= score_tolerance) {
        best_tree = std::move(candidate);
        best_fit = std::move(fit);
      } else {
        // A numerical or active-set discrepancy must not change the search result.
        best_tree = Tree{};
        best_fit = FitResult{};
        best_fit.sum_squares = result.fit.sum_squares - resolution;
        improved = false;
        for (const auto& move : moves) exact_score(move);
        if (!improved) {
          result.local_optimum = true;
          return result;
        }
      }
    }
    result.tree = std::move(best_tree);
    result.fit = std::move(best_fit);
    ++result.accepted_moves;
  }
}

}  // namespace

NniSearchResult nni_search(const Tree& start,
                            const DistanceMatrix& distances,
                            const std::vector<std::string>& distance_labels,
                            const FitOptions& options,
                            std::size_t max_moves) {
  return nni_search_impl(start, distances, distance_labels, options, max_moves, false);
}

NniSearchResult nni_search_incremental(const Tree& start,
                                       const DistanceMatrix& distances,
                                       const std::vector<std::string>& distance_labels,
                                       const FitOptions& options,
                                       std::size_t max_moves) {
  return nni_search_impl(start, distances, distance_labels, options, max_moves, true);
}

}  // namespace phylocore
