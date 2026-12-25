#include "phylocore/search.hpp"

#include "phylocore/ensemble.hpp"
#include "dense_cholesky.hpp"
#include "fit_internal.hpp"
#include "tree_internal.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <utility>
#include <vector>

namespace phylocore {
namespace {

bool is_unrooted_binary(const Tree& tree) {
  if (tree.taxon_count() < 3) return false;
  if (tree.edges.size() != 2 * tree.taxon_count() - 3) return false;
  for (std::size_t node = 0; node < tree.adjacency.size(); ++node) {
    const std::size_t degree = tree.adjacency[node].size();
    if (tree.is_taxon(static_cast<int>(node))) {
      if (degree != 1) return false;
    } else if (degree != 3) {
      return false;
    }
  }
  return true;
}

std::vector<int> edge_sides(const Tree& tree, int excluded_edge) {
  std::vector<int> side(tree.adjacency.size(), -1);
  const auto& edge = tree.edges[static_cast<std::size_t>(excluded_edge)];
  std::vector<int> stack{edge.u};
  side[static_cast<std::size_t>(edge.u)] = 0;
  while (!stack.empty()) {
    const int node = stack.back();
    stack.pop_back();
    for (const auto& [neighbor, edge_id] : tree.adjacency[static_cast<std::size_t>(node)]) {
      if (edge_id == excluded_edge || side[static_cast<std::size_t>(neighbor)] >= 0) continue;
      side[static_cast<std::size_t>(neighbor)] = 0;
      stack.push_back(neighbor);
    }
  }
  stack.push_back(edge.v);
  side[static_cast<std::size_t>(edge.v)] = 1;
  while (!stack.empty()) {
    const int node = stack.back();
    stack.pop_back();
    for (const auto& [neighbor, edge_id] : tree.adjacency[static_cast<std::size_t>(node)]) {
      if (edge_id == excluded_edge || side[static_cast<std::size_t>(neighbor)] >= 0) continue;
      side[static_cast<std::size_t>(neighbor)] = 1;
      stack.push_back(neighbor);
    }
  }
  return side;
}

using TopologyKey = std::set<std::vector<std::uint64_t>>;

TopologyKey topology_key(const Tree& tree) {
  TopologyKey result;
  for (const auto& split : extract_splits(tree)) result.insert(split.mask);
  return result;
}

std::vector<SplitMask> edge_split_masks(const Tree& tree) {
  const std::size_t node_count = tree.adjacency.size();
  const std::size_t words = (tree.taxon_count() + 63) / 64;
  std::vector<int> parent(node_count, -1);
  std::vector<int> parent_edge(node_count, -1);
  std::vector<int> order{tree.root};
  parent[static_cast<std::size_t>(tree.root)] = tree.root;
  for (std::size_t cursor = 0; cursor < order.size(); ++cursor) {
    const int node = order[cursor];
    for (const auto& [next, edge] : tree.adjacency[static_cast<std::size_t>(node)]) {
      if (next == parent[static_cast<std::size_t>(node)]) continue;
      parent[static_cast<std::size_t>(next)] = node;
      parent_edge[static_cast<std::size_t>(next)] = edge;
      order.push_back(next);
    }
  }
  std::vector<SplitMask> masks(node_count, SplitMask(words, 0));
  for (std::size_t taxon = 0; taxon < tree.taxon_count(); ++taxon) {
    const auto node = static_cast<std::size_t>(tree.taxon_node(taxon));
    masks[node][taxon / 64] |= std::uint64_t{1} << (taxon % 64);
  }
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const int node = *it;
    if (parent[static_cast<std::size_t>(node)] == node) continue;
    for (std::size_t word = 0; word < words; ++word) {
      masks[static_cast<std::size_t>(parent[static_cast<std::size_t>(node)])][word] |=
          masks[static_cast<std::size_t>(node)][word];
    }
  }
  std::vector<SplitMask> result(tree.edges.size());
  for (std::size_t node = 0; node < node_count; ++node) {
    if (parent[node] == static_cast<int>(node)) continue;
    result[static_cast<std::size_t>(parent_edge[node])] =
        canonical_split(std::move(masks[node]), tree.taxon_count());
  }
  return result;
}

TopologyKey topology_key_from_masks(const std::vector<SplitMask>& masks,
                                    std::size_t taxon_count) {
  TopologyKey result;
  for (const auto& mask : masks) {
    const std::size_t side = popcount(mask);
    if (side >= 2 && side <= taxon_count - 2) result.insert(mask);
  }
  return result;
}

struct SprCandidate {
  SprMove move;
  Tree tree;
  std::vector<SplitMask> masks;
};

template <typename Function>
void enumerate_spr_candidates(const Tree& tree, Function&& emit) {
  tree.validate();
  if (tree.taxon_count() < 4) return;
  if (!is_unrooted_binary(tree)) throw Error("SPR requires an unrooted binary tree");

  const TopologyKey original = topology_key(tree);
  std::set<TopologyKey> seen;
  seen.insert(original);
  for (std::size_t prune = 0; prune < tree.edges.size(); ++prune) {
    const auto side = edge_sides(tree, static_cast<int>(prune));
    const auto& prune_edge = tree.edges[prune];
    for (const bool transplant_u : {false, true}) {
      const int retained = transplant_u ? prune_edge.v : prune_edge.u;
      const int retained_side = side[static_cast<std::size_t>(retained)];
      for (std::size_t target = 0; target < tree.edges.size(); ++target) {
        if (target == prune) continue;
        const auto& target_edge = tree.edges[target];
        if (side[static_cast<std::size_t>(target_edge.u)] != retained_side ||
            side[static_cast<std::size_t>(target_edge.v)] != retained_side) {
          continue;
        }
        const SprMove move{static_cast<int>(prune), static_cast<int>(target), transplant_u};
        auto candidate_tree = apply_spr(tree, move);
        auto candidate_masks = edge_split_masks(candidate_tree);
        auto key = topology_key_from_masks(candidate_masks, tree.taxon_count());
        if (seen.insert(key).second) {
          emit(SprCandidate{move, std::move(candidate_tree), std::move(candidate_masks)});
        }
      }
    }
  }
}

double dot_product(const std::vector<double>& first, const std::vector<double>& second) {
  double result = 0.0;
  for (std::size_t i = 0; i < first.size(); ++i) result += first[i] * second[i];
  return result;
}

std::optional<std::vector<double>> solve_dense(std::vector<double> matrix,
                                                 std::size_t dimension,
                                                 std::vector<double> rhs) {
  for (std::size_t column = 0; column < dimension; ++column) {
    std::size_t pivot = column;
    for (std::size_t row = column + 1; row < dimension; ++row) {
      if (std::abs(matrix[row * dimension + column]) >
          std::abs(matrix[pivot * dimension + column])) {
        pivot = row;
      }
    }
    if (!(std::abs(matrix[pivot * dimension + column]) > 1e-14)) return std::nullopt;
    if (pivot != column) {
      for (std::size_t j = column; j < dimension; ++j) {
        std::swap(matrix[pivot * dimension + j], matrix[column * dimension + j]);
      }
      std::swap(rhs[pivot], rhs[column]);
    }
    const double diagonal = matrix[column * dimension + column];
    for (std::size_t row = column + 1; row < dimension; ++row) {
      const double factor = matrix[row * dimension + column] / diagonal;
      if (factor == 0.0) continue;
      for (std::size_t j = column + 1; j < dimension; ++j) {
        matrix[row * dimension + j] -= factor * matrix[column * dimension + j];
      }
      rhs[row] -= factor * rhs[column];
    }
  }
  std::vector<double> result(dimension, 0.0);
  for (std::size_t row = dimension; row-- > 0;) {
    double value = rhs[row];
    for (std::size_t column = row + 1; column < dimension; ++column) {
      value -= matrix[row * dimension + column] * result[column];
    }
    result[row] = value / matrix[row * dimension + row];
  }
  return result;
}

class UpdatedNormalSystem {
 public:
  UpdatedNormalSystem(const SubmatrixCholesky& factor,
                      const std::vector<double>& rhs,
                      const std::vector<double>& g,
                      const std::vector<double>& m,
                      const std::vector<std::size_t>& changed)
      : factor_(factor), changed_(changed), rank_(changed.size()) {
    const std::size_t p = rhs.size();
    const std::size_t twice = 2 * rank_;
    z_.assign(p * twice, 0.0);
    for (std::size_t column = 0; column < rank_; ++column) {
      for (std::size_t row = 0; row < p; ++row) {
        z_[row * twice + column] = g[row * rank_ + column];
      }
    }
    for (std::size_t column = 0; column < rank_; ++column) {
      z_[changed_[column] * twice + rank_ + column] = 1.0;
    }

    inverse_z_.assign(p * twice, 0.0);
    for (std::size_t column = 0; column < twice; ++column) {
      std::vector<double> column_rhs(p, 0.0);
      for (std::size_t row = 0; row < p; ++row) {
        column_rhs[row] = z_[row * twice + column];
      }
      const auto solved = factor_.solve(column_rhs);
      for (std::size_t row = 0; row < p; ++row) {
        inverse_z_[row * twice + column] = solved[row];
      }
    }

    small_.assign(twice * twice, 0.0);
    for (std::size_t row = 0; row < rank_; ++row) {
      for (std::size_t column = 0; column < rank_; ++column) {
        small_[row * twice + column] = -m[row * rank_ + column];
        small_[row * twice + rank_ + column] = row == column ? 1.0 : 0.0;
        small_[(rank_ + row) * twice + column] = row == column ? 1.0 : 0.0;
      }
    }
    for (std::size_t row = 0; row < twice; ++row) {
      for (std::size_t column = 0; column < twice; ++column) {
        double value = 0.0;
        for (std::size_t k = 0; k < p; ++k) {
          value += z_[k * twice + row] * inverse_z_[k * twice + column];
        }
        small_[row * twice + column] += value;
      }
    }
  }

  bool usable() const { return rank_ > 0; }

  std::optional<std::vector<double>> solve(const std::vector<double>& rhs) const {
    const std::size_t p = rhs.size();
    const std::size_t twice = 2 * rank_;
    auto base = factor_.solve(rhs);
    std::vector<double> projected(twice, 0.0);
    for (std::size_t column = 0; column < twice; ++column) {
      for (std::size_t row = 0; row < p; ++row) {
        projected[column] += z_[row * twice + column] * base[row];
      }
    }
    const auto coefficients = solve_dense(small_, twice, std::move(projected));
    if (!coefficients) return std::nullopt;
    for (std::size_t row = 0; row < p; ++row) {
      double correction = 0.0;
      for (std::size_t column = 0; column < twice; ++column) {
        correction += inverse_z_[row * twice + column] * (*coefficients)[column];
      }
      base[row] -= correction;
    }
    return base;
  }

 private:
  const SubmatrixCholesky& factor_;
  std::vector<std::size_t> changed_;
  std::size_t rank_ = 0;
  std::vector<double> z_;
  std::vector<double> inverse_z_;
  std::vector<double> small_;
};

struct NormalUpdate {
  std::vector<std::size_t> changed;
  std::vector<double> u;  // observations × rank, row-major
  std::vector<double> g;  // parameters × rank, row-major
  std::vector<double> m;  // rank × rank
  std::vector<double> q;
};

NormalUpdate select_update(const NormalUpdate& update,
                           const std::vector<std::size_t>& indices) {
  NormalUpdate result;
  const std::size_t observations = update.u.size() / update.changed.size();
  const std::size_t parameters = update.g.size() / update.changed.size();
  const std::size_t rank = indices.size();
  result.changed.reserve(rank);
  result.u.assign(observations * rank, 0.0);
  result.g.assign(parameters * rank, 0.0);
  result.m.assign(rank * rank, 0.0);
  result.q.assign(rank, 0.0);
  for (std::size_t column = 0; column < rank; ++column) {
    const std::size_t source = indices[column];
    result.changed.push_back(update.changed[source]);
    result.q[column] = update.q[source];
    for (std::size_t row = 0; row < observations; ++row) {
      result.u[row * rank + column] = update.u[row * update.changed.size() + source];
    }
    for (std::size_t row = 0; row < parameters; ++row) {
      result.g[row * rank + column] = update.g[row * update.changed.size() + source];
    }
    for (std::size_t other = 0; other < rank; ++other) {
      result.m[column * rank + other] =
          update.m[source * update.changed.size() + indices[other]];
    }
  }
  return result;
}

class IncrementalSprScorer {
 public:
  IncrementalSprScorer(const Tree& tree,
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
    weighted_observed_.resize(observations_.value.size());
    for (std::size_t i = 0; i < observations_.value.size(); ++i) {
      weighted_observed_[i] = observations_.weight[i] * observations_.value[i];
      data_scale_squared += observations_.weight[i] * observations_.value[i] *
                            observations_.value[i];
    }
    data_scale_ = std::sqrt(data_scale_squared);
    rhs_ = op_.adjoint(weighted_observed_);
    free_.resize(parameters_.size());
    std::vector<std::size_t> free_indices;
    for (std::size_t i = 0; i < parameters_.size(); ++i) {
      free_[i] = parameters_[i] > 0.0;
      if (free_[i]) free_indices.push_back(i);
    }
    normal_ = op_.normal_matrix(observations_.weight);
    factor_ = std::make_unique<SubmatrixCholesky>(normal_, parameters_.size(),
                                                  std::move(free_indices));
    usable_ = factor_->full_rank();
    if (!usable_) return;

    std::vector<std::size_t> all_indices(parameters_.size());
    for (std::size_t i = 0; i < all_indices.size(); ++i) all_indices[i] = i;
    unconstrained_factor_ = std::make_unique<SubmatrixCholesky>(
        normal_, parameters_.size(), std::move(all_indices));
    unconstrained_usable_ = unconstrained_factor_->full_rank();

    masks_ = edge_split_masks(tree_);
    for (std::size_t edge = 0; edge < masks_.size(); ++edge) {
      split_to_parameter_.emplace(masks_[edge], op_.parameter_for_edge(edge));
    }
  }

  bool usable() const { return usable_; }

  struct Result {
    bool pruned = false;
    double sum_squares = 0.0;
  };

  std::optional<Result> score(const SprCandidate& spr_candidate, double cutoff) {
    if (!usable_) return std::nullopt;
    auto update = build_update(spr_candidate);
    if (!update) return std::nullopt;
    if (update->changed.size() > max_rank_) return std::nullopt;

    if (unconstrained_usable_) {
      auto lower_rhs = rhs_;
      for (std::size_t i = 0; i < update->changed.size(); ++i) {
        lower_rhs[update->changed[i]] += update->q[i];
      }
      UpdatedNormalSystem system(*unconstrained_factor_, lower_rhs, update->g,
                                 update->m, update->changed);
      const auto lower_solution = system.solve(lower_rhs);
      if (lower_solution) {
        const auto evaluation = evaluate(*lower_solution, *update);
        if (evaluation) {
          const auto gap_vector = system.solve(evaluation->gradient);
          if (gap_vector) {
            const double gap = 0.5 * dot_product(evaluation->gradient, *gap_vector);
            const double scale = std::max({1.0, std::abs(evaluation->sum_squares),
                                           std::abs(gap), std::abs(cutoff)});
            const double rounding = 1e-9 * scale;
            const double lower_bound =
                evaluation->sum_squares - 2.0 * std::max(0.0, gap) - rounding;
            if (std::isfinite(lower_bound) && lower_bound >= cutoff) {
              return Result{true, 0.0};
            }
          }
        }
      }
    }

    std::vector<std::size_t> free_changed;
    for (std::size_t i = 0; i < update->changed.size(); ++i) {
      if (free_[update->changed[i]]) free_changed.push_back(i);
    }
    std::optional<std::vector<double>> candidate;
    if (free_changed.empty()) {
      candidate = parameters_;
    } else {
      const auto active_update = select_update(*update, free_changed);
      auto active_rhs = rhs_;
      for (std::size_t i = 0; i < active_update.changed.size(); ++i) {
        active_rhs[active_update.changed[i]] += active_update.q[i];
      }
      UpdatedNormalSystem system(*factor_, active_rhs, active_update.g,
                                 active_update.m, active_update.changed);
      candidate = system.solve(active_rhs);
      if (candidate) {
        for (std::size_t i = 0; i < candidate->size(); ++i) {
          if (!free_[i]) (*candidate)[i] = 0.0;
        }
      }
    }
    if (candidate) {
      bool feasible = true;
      for (std::size_t i = 0; i < candidate->size(); ++i) {
        if (!std::isfinite((*candidate)[i]) || (!free_[i] && (*candidate)[i] != 0.0) ||
            (free_[i] && (*candidate)[i] < 0.0)) {
          feasible = false;
          break;
        }
      }
      if (feasible) {
        auto evaluation = evaluate(*candidate, *update);
        if (evaluation && kkt(evaluation->gradient)) {
          return Result{false, evaluation->sum_squares};
        }
      }
    }

    return std::nullopt;
  }

 private:
  struct Evaluation {
    double sum_squares = 0.0;
    std::vector<double> gradient;
  };

  std::optional<NormalUpdate> build_update(const SprCandidate& candidate) {
    const auto& candidate_masks = candidate.masks;
    std::map<SplitMask, int> candidate_parameters;
    for (std::size_t edge = 0; edge < candidate_masks.size(); ++edge) {
      candidate_parameters.emplace(candidate_masks[edge], static_cast<int>(edge));
    }
    std::vector<std::pair<SplitMask, int>> removed;
    std::vector<std::pair<SplitMask, int>> added;
    for (const auto& [mask, parameter] : split_to_parameter_) {
      if (!candidate_parameters.contains(mask)) removed.emplace_back(mask, parameter);
    }
    for (const auto& [mask, edge] : candidate_parameters) {
      if (!split_to_parameter_.contains(mask)) added.emplace_back(mask, edge);
    }
    if (removed.size() != added.size() || removed.empty()) return std::nullopt;
    auto less = [](const auto& first, const auto& second) { return first.first < second.first; };
    std::sort(removed.begin(), removed.end(), less);
    std::sort(added.begin(), added.end(), less);

    NormalUpdate update;
    const std::size_t rank = removed.size();
    update.changed.resize(rank);
    update.u.assign(observations_.pairs.size() * rank, 0.0);
    for (std::size_t column = 0; column < rank; ++column) {
      update.changed[column] = static_cast<std::size_t>(removed[column].second);
      for (std::size_t row = 0; row < observations_.pairs.size(); ++row) {
        const auto [first, second] = observations_.pairs[row];
        const int before = contains(removed[column].first, first) !=
                                   contains(removed[column].first, second)
                               ? 1
                               : 0;
        const int after = contains(added[column].first, first) !=
                                  contains(added[column].first, second)
                              ? 1
                              : 0;
        update.u[row * rank + column] = static_cast<double>(after - before);
      }
    }
    update.g.assign(parameters_.size() * rank, 0.0);
    update.m.assign(rank * rank, 0.0);
    update.q.assign(rank, 0.0);
    for (std::size_t column = 0; column < rank; ++column) {
      std::vector<double> weighted(observations_.pairs.size());
      for (std::size_t row = 0; row < weighted.size(); ++row) {
        const double value = update.u[row * rank + column];
        weighted[row] = observations_.weight[row] * value;
        update.q[column] += weighted[row] * observations_.value[row];
      }
      const auto gradient = op_.adjoint(weighted);
      for (std::size_t row = 0; row < gradient.size(); ++row) {
        update.g[row * rank + column] = gradient[row];
      }
      for (std::size_t other = 0; other < rank; ++other) {
        double value = 0.0;
        for (std::size_t row = 0; row < weighted.size(); ++row) {
          value += weighted[row] * update.u[row * rank + other];
        }
        update.m[column * rank + other] = value;
      }
    }
    return update;
  }

  std::optional<Evaluation> evaluate(const std::vector<double>& candidate,
                                     const NormalUpdate& update) {
    const auto prediction = op_.forward(candidate);
    std::vector<double> weighted_residual(prediction.size());
    double sum_squares = 0.0;
    const std::size_t rank = update.changed.size();
    for (std::size_t row = 0; row < prediction.size(); ++row) {
      double value = prediction[row];
      for (std::size_t column = 0; column < rank; ++column) {
        value += update.u[row * rank + column] * candidate[update.changed[column]];
      }
      value -= observations_.value[row];
      weighted_residual[row] = observations_.weight[row] * value;
      sum_squares += observations_.weight[row] * value * value;
    }
    if (!std::isfinite(sum_squares)) return std::nullopt;
    Evaluation result;
    result.sum_squares = sum_squares;
    result.gradient = op_.adjoint(weighted_residual);
    for (std::size_t column = 0; column < rank; ++column) {
      double correction = 0.0;
      for (std::size_t row = 0; row < weighted_residual.size(); ++row) {
        correction += update.u[row * rank + column] * weighted_residual[row];
      }
      result.gradient[update.changed[column]] += correction;
    }
    return result;
  }

  bool kkt(const std::vector<double>& gradient) const {
    const double tolerance =
        10.0 * options_.kkt_tolerance * std::max(1.0, data_scale_);
    for (std::size_t i = 0; i < gradient.size(); ++i) {
      if (free_[i] ? std::abs(gradient[i]) > tolerance : gradient[i] < -tolerance) {
        return false;
      }
    }
    return true;
  }

  static constexpr std::size_t max_rank_ = 12;
  const Tree& tree_;
  FitOptions options_;
  detail::FitObservations observations_;
  TreePathOperator op_;
  std::vector<double> parameters_;
  std::vector<double> weighted_observed_;
  std::vector<double> rhs_;
  std::vector<double> normal_;
  std::vector<bool> free_;
  std::unique_ptr<SubmatrixCholesky> factor_;
  std::unique_ptr<SubmatrixCholesky> unconstrained_factor_;
  std::vector<SplitMask> masks_;
  std::map<SplitMask, int> split_to_parameter_;
  double data_scale_ = 0.0;
  double current_sum_squares_ = 0.0;
  bool usable_ = false;
  bool unconstrained_usable_ = false;
};

}  // namespace

std::vector<SprMove> spr_moves(const Tree& tree) {
  std::vector<SprMove> result;
  enumerate_spr_candidates(tree, [&](SprCandidate&& candidate) {
    result.push_back(candidate.move);
  });
  return result;
}

Tree apply_spr(const Tree& tree, const SprMove& move) {
  tree.validate();
  if (tree.taxon_count() < 4) throw Error("SPR requires at least four taxa");
  if (!is_unrooted_binary(tree)) throw Error("SPR requires an unrooted binary tree");
  if (move.prune_edge < 0 || move.target_edge < 0 ||
      static_cast<std::size_t>(move.prune_edge) >= tree.edges.size() ||
      static_cast<std::size_t>(move.target_edge) >= tree.edges.size() ||
      move.prune_edge == move.target_edge) {
    throw Error("invalid subtree prune-and-regraft move");
  }

  const auto& prune = tree.edges[static_cast<std::size_t>(move.prune_edge)];
  const auto& target = tree.edges[static_cast<std::size_t>(move.target_edge)];
  const auto side = edge_sides(tree, move.prune_edge);
  const int transplant = move.transplant_u ? prune.u : prune.v;
  const int retained = move.transplant_u ? prune.v : prune.u;
  const int retained_side = side[static_cast<std::size_t>(retained)];
  if (side[static_cast<std::size_t>(target.u)] != retained_side ||
      side[static_cast<std::size_t>(target.v)] != retained_side) {
    throw Error("SPR target edge is not in the retained component");
  }

  const int new_node = static_cast<int>(tree.adjacency.size());
  std::vector<TreeEdge> edges;
  std::vector<bool> edge_active;
  std::vector<bool> node_active(static_cast<std::size_t>(new_node + 1), true);
  const auto add_edge = [&](int u, int v, double length) {
    edges.push_back({u, v, length});
    edge_active.push_back(true);
  };
  for (std::size_t edge = 0; edge < tree.edges.size(); ++edge) {
    if (static_cast<int>(edge) == move.prune_edge ||
        static_cast<int>(edge) == move.target_edge) {
      continue;
    }
    add_edge(tree.edges[edge].u, tree.edges[edge].v, tree.edges[edge].length);
  }
  add_edge(target.u, new_node, target.length / 2.0);
  add_edge(new_node, target.v, target.length / 2.0);
  add_edge(transplant, new_node, prune.length);

  for (;;) {
    std::vector<int> degree(static_cast<std::size_t>(new_node + 1), 0);
    for (std::size_t edge = 0; edge < edges.size(); ++edge) {
      if (!edge_active[edge]) continue;
      ++degree[static_cast<std::size_t>(edges[edge].u)];
      ++degree[static_cast<std::size_t>(edges[edge].v)];
    }
    bool suppressed = false;
    for (int node = 0; node <= new_node && !suppressed; ++node) {
      const auto index = static_cast<std::size_t>(node);
      if (!node_active[index] || (node < static_cast<int>(tree.adjacency.size()) &&
                                  tree.is_taxon(node))) {
        continue;
      }
      if (degree[index] != 2) continue;
      std::vector<std::pair<int, double>> neighbors;
      for (std::size_t edge = 0; edge < edges.size(); ++edge) {
        if (!edge_active[edge]) continue;
        const auto& current = edges[edge];
        if (current.u == node) neighbors.emplace_back(current.v, current.length);
        if (current.v == node) neighbors.emplace_back(current.u, current.length);
      }
      if (neighbors.size() != 2 || neighbors[0].first == neighbors[1].first) {
        throw Error("invalid degree-2 node during SPR");
      }
      for (std::size_t edge = 0; edge < edges.size(); ++edge) {
        if (!edge_active[edge]) continue;
        const auto& current = edges[edge];
        if (current.u == node || current.v == node) edge_active[edge] = false;
      }
      node_active[index] = false;
      add_edge(neighbors[0].first, neighbors[1].first,
               neighbors[0].second + neighbors[1].second);
      suppressed = true;
    }
    if (!suppressed) break;
  }

  Tree result;
  for (const auto& label : tree.taxon_labels) result.add_taxon(label.value());
  std::vector<int> node_map(static_cast<std::size_t>(new_node + 1), -1);
  for (std::size_t taxon = 0; taxon < tree.taxon_count(); ++taxon) {
    node_map[static_cast<std::size_t>(tree.taxon_node(taxon))] = result.taxon_node(taxon);
  }
  for (int node = 0; node <= new_node; ++node) {
    const auto index = static_cast<std::size_t>(node);
    if (!node_active[index] || node_map[index] >= 0) continue;
    node_map[index] = result.add_internal_node();
  }
  for (std::size_t edge = 0; edge < edges.size(); ++edge) {
    if (!edge_active[edge]) continue;
    const auto& current = edges[edge];
    result.add_edge(node_map[static_cast<std::size_t>(current.u)],
                    node_map[static_cast<std::size_t>(current.v)], current.length);
  }
  result.root = node_map[static_cast<std::size_t>(new_node)];
  if (result.root < 0) {
    for (int node = 0; node < static_cast<int>(result.adjacency.size()); ++node) {
      if (!result.is_taxon(node)) {
        result.root = node;
        break;
      }
    }
  }
  result.validate();
  return result;
}

namespace {

SprSearchResult spr_search_impl(const Tree& start,
                                const DistanceMatrix& distances,
                                const std::vector<std::string>& distance_labels,
                                const FitOptions& options,
                                std::size_t max_moves,
                                bool incremental) {
  SprSearchResult result;
  result.tree = unroot(start);
  result.fit = fit_branches(result.tree, distances, distance_labels, options);
  result.initial_sum_squares = result.fit.sum_squares;
  result.evaluated_trees = 1;
  const double resolution = std::numeric_limits<double>::epsilon() *
                            static_cast<double>(result.tree.edges.size()) *
                            result.fit.total_sum_squares;

  for (;;) {
    Tree best_tree;
    FitResult best_fit;
    best_fit.sum_squares = result.fit.sum_squares - resolution;
    bool best_incremental = false;
    bool improved = false;
    const auto exact_score = [&](SprCandidate& candidate) {
      auto fit = fit_branches(candidate.tree, distances, distance_labels, options);
      if (fit.sum_squares < best_fit.sum_squares) {
        best_tree = std::move(candidate.tree);
        best_fit = std::move(fit);
        best_incremental = false;
        improved = true;
      }
    };

    std::unique_ptr<IncrementalSprScorer> scorer;
    if (incremental && options.nonnegative) {
      scorer = std::make_unique<IncrementalSprScorer>(
          result.tree, distances, distance_labels, options, result.fit);
    }
    const bool use_incremental = scorer && scorer->usable();
    enumerate_spr_candidates(result.tree, [&](SprCandidate&& candidate) {
      ++result.evaluated_trees;
      if (use_incremental) {
        const auto score = scorer->score(candidate, best_fit.sum_squares);
        if (score) {
          if (score->pruned) {
            ++result.pruned_trees;
            return;
          }
          ++result.incremental_scores;
          if (score->sum_squares < best_fit.sum_squares) {
            best_tree = std::move(candidate.tree);
            best_fit = FitResult{};
            best_fit.sum_squares = score->sum_squares;
            best_incremental = true;
            improved = true;
          }
          return;
        }
        ++result.exact_fallbacks;
      }
      exact_score(candidate);
    });
    if (!improved) {
      result.local_optimum = true;
      return result;
    }
    if (result.accepted_moves == max_moves) return result;
    if (best_incremental) {
      auto fit = fit_branches(best_tree, distances, distance_labels, options);
      const double score_tolerance =
          1e-10 * std::max(1.0, std::abs(best_fit.sum_squares));
      if (fit.sum_squares < result.fit.sum_squares - resolution &&
          std::abs(fit.sum_squares - best_fit.sum_squares) <= score_tolerance) {
        best_fit = std::move(fit);
      } else {
        best_tree = Tree{};
        best_fit = FitResult{};
        best_fit.sum_squares = result.fit.sum_squares - resolution;
        improved = false;
        enumerate_spr_candidates(result.tree, [&](SprCandidate&& candidate) {
          exact_score(candidate);
        });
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

SprSearchResult spr_search(const Tree& start,
                            const DistanceMatrix& distances,
                            const std::vector<std::string>& distance_labels,
                            const FitOptions& options,
                            std::size_t max_moves) {
  return spr_search_impl(start, distances, distance_labels, options, max_moves, false);
}

SprSearchResult spr_search_incremental(const Tree& start,
                                       const DistanceMatrix& distances,
                                       const std::vector<std::string>& distance_labels,
                                       const FitOptions& options,
                                       std::size_t max_moves) {
  return spr_search_impl(start, distances, distance_labels, options, max_moves, true);
}

}  // namespace phylocore
