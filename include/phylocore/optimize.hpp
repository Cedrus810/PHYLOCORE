#pragma once

#include "phylocore/operators.hpp"

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace phylocore {

enum class FitObjective {
  LeastSquares,
  FitchMargoliash,
};

struct FitOptions {
  FitObjective objective = FitObjective::FitchMargoliash;
  double power = 2.0;
  double zero_distance_epsilon = 1e-6;
  bool nonnegative = true;
  std::size_t max_iterations = 10000;
  double tolerance = 1e-10;
  double kkt_tolerance = 1e-8;
};

struct FitResult {
  std::vector<double> parameters;
  std::vector<double> branch_lengths;
  double objective = 0.0;
  double sum_squares = 0.0;
  double total_sum_squares = 0.0;  // weighted squares of the distances themselves
  double gradient_norm = 0.0;
  double kkt_residual = 0.0;
  std::size_t iterations = 0;
  std::size_t observations = 0;
  bool converged = false;
};

// Derivatives of the fitted branch lengths with respect to the distances, by
// implicit differentiation of the optimality conditions at a fixed topology.
//
// `fitted_tree` must be the output of fit_branches for the same arguments. The
// set of branches at the zero bound is held fixed, so the result is the exact
// derivative only while weakly_active_count() is zero; otherwise it is the
// derivative for one side of a kink.
class FitSensitivity {
 public:
  FitSensitivity(const Tree& fitted_tree,
                 const DistanceMatrix& distances,
                 const std::vector<std::string>& distance_labels,
                 const FitOptions& options = {});
  ~FitSensitivity();
  FitSensitivity(FitSensitivity&&) noexcept;
  FitSensitivity& operator=(FitSensitivity&&) noexcept;

  // Change of each branch length (by edge ID) for a change of the distances.
  std::vector<double> jvp(const DistanceMatrix& distance_tangent) const;

  // Gradient with respect to each unordered pair distance, given the gradient
  // with respect to each branch length (by edge ID). Missing pairs get zero.
  DistanceMatrix vjp(const std::vector<double>& branch_cotangent) const;

  // Branches fixed at zero, and those whose multiplier is zero within rounding.
  std::size_t active_count() const;
  std::size_t weakly_active_count() const;

 private:
  struct State;
  std::unique_ptr<State> state_;
};

FitResult fit_branches(Tree& tree,
                       const DistanceMatrix& distances,
                       const std::vector<std::string>& distance_labels,
                       const FitOptions& options = {});

}  // namespace phylocore
