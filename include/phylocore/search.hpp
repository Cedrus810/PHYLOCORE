#pragma once

#include "phylocore/optimize.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace phylocore {

// One nearest-neighbor interchange: across internal edge `edge`, exchange a
// subtree at one end with subtree `swap` (0 or 1) at the other end.
struct NniMove {
  int edge = -1;
  int swap = 0;
};

// The same unrooted tree without unlabeled degree-2 nodes such as a bifurcating
// root. Taxon IDs are kept; node and edge IDs may change.
Tree unroot(const Tree& tree);

// All interchanges across internal edges whose two ends both have degree 3.
std::vector<NniMove> nni_moves(const Tree& tree);
Tree apply_nni(const Tree& tree, const NniMove& move);

struct NniSearchResult {
  Tree tree;      // unrooted, with fitted branch lengths
  FitResult fit;  // fit of `tree`
  double initial_sum_squares = 0.0;
  std::size_t accepted_moves = 0;
  std::size_t evaluated_trees = 0;
  std::size_t incremental_scores = 0;
  std::size_t exact_fallbacks = 0;
  std::size_t pruned_trees = 0;
  // True when no neighbor improves the objective; false when max_moves was reached.
  bool local_optimum = false;
};

// One subtree prune-and-regraft move. Remove `prune_edge`, transplant the
// component at `u` when `transplant_u` is true (otherwise the component at `v`),
// and subdivide `target_edge` in the retained component with the transplanted
// subtree. Node and edge IDs may change after applying the move.
struct SprMove {
  int prune_edge = -1;
  int target_edge = -1;
  bool transplant_u = false;
};

struct SprSearchResult {
  Tree tree;      // unrooted, with fitted branch lengths
  FitResult fit;  // fit of `tree`
  double initial_sum_squares = 0.0;
  std::size_t accepted_moves = 0;
  std::size_t evaluated_trees = 0;
  std::size_t incremental_scores = 0;
  std::size_t exact_fallbacks = 0;
  std::size_t pruned_trees = 0;
  bool local_optimum = false;
};

// Steepest-descent topology search. Every neighbor is scored by a full
// fit_branches call and the best one is accepted until none improves.
NniSearchResult nni_search(const Tree& start,
                           const DistanceMatrix& distances,
                           const std::vector<std::string>& distance_labels,
                           const FitOptions& options = {},
                           std::size_t max_moves = static_cast<std::size_t>(-1));

// Same search. Low-rank updates score candidates while the incumbent active set
// stays valid; an unconstrained lower bound prunes candidates that cannot improve
// the incumbent. Remaining candidates use fit_branches.
NniSearchResult nni_search_incremental(const Tree& start,
                                       const DistanceMatrix& distances,
                                       const std::vector<std::string>& distance_labels,
                                       const FitOptions& options = {},
                                       std::size_t max_moves = static_cast<std::size_t>(-1));

// Distinct SPR neighbors of an unrooted binary tree. The original topology is
// excluded; NNI neighbors are included. Non-binary trees are rejected.
std::vector<SprMove> spr_moves(const Tree& tree);
Tree apply_spr(const Tree& tree, const SprMove& move);

// Steepest-descent SPR search. Every distinct neighbor is scored by a full
// fit_branches call and the best one is accepted until none improves.
SprSearchResult spr_search(const Tree& start,
                           const DistanceMatrix& distances,
                           const std::vector<std::string>& distance_labels,
                           const FitOptions& options = {},
                           std::size_t max_moves = static_cast<std::size_t>(-1));

// Same search. Changed split columns are handled with low-rank normal-equation
// updates while the incumbent active set stays valid; an unconstrained lower
// bound prunes candidates that cannot improve. Remaining candidates use
// fit_branches, so the search result is unchanged.
SprSearchResult spr_search_incremental(const Tree& start,
                                       const DistanceMatrix& distances,
                                       const std::vector<std::string>& distance_labels,
                                       const FitOptions& options = {},
                                       std::size_t max_moves = static_cast<std::size_t>(-1));

}  // namespace phylocore
