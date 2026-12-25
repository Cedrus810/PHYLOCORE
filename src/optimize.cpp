#include "phylocore/optimize.hpp"

#include "fit_internal.hpp"
#include "dense_cholesky.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>

namespace phylocore {
namespace {

double dot(const std::vector<double>& a, const std::vector<double>& b) {
  double result = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) result += a[i] * b[i];
  return result;
}

double norm(const std::vector<double>& values) {
  return std::sqrt(std::max(0.0, dot(values, values)));
}

struct WeightedProblem {
  const TreePathOperator& op;
  std::vector<double> observed;
  std::vector<double> weight;
  std::vector<double> sqrt_weight;

  explicit WeightedProblem(const TreePathOperator& path_operator,
                           std::vector<double> distances,
                           std::vector<double> weights)
      : op(path_operator), observed(std::move(distances)), weight(std::move(weights)) {
    if (observed.size() != op.pair_count() || weight.size() != op.pair_count()) {
      throw Error("distance observation count does not match tree pair count");
    }
    sqrt_weight.resize(weight.size());
    for (std::size_t i = 0; i < weight.size(); ++i) {
      if (!(weight[i] >= 0.0) || !std::isfinite(weight[i])) throw Error("invalid fit weight");
      sqrt_weight[i] = std::sqrt(weight[i]);
    }
  }

  std::vector<double> matvec(const std::vector<double>& parameters) const {
    auto result = op.forward(parameters);
    for (std::size_t i = 0; i < result.size(); ++i) result[i] *= sqrt_weight[i];
    return result;
  }

  std::vector<double> rmatvec(const std::vector<double>& values) const {
    auto scaled = values;
    for (std::size_t i = 0; i < scaled.size(); ++i) scaled[i] *= sqrt_weight[i];
    return op.adjoint(scaled);
  }

  std::vector<double> residual(const std::vector<double>& parameters) const {
    auto result = op.forward(parameters);
    for (std::size_t i = 0; i < result.size(); ++i) result[i] -= observed[i];
    return result;
  }

  double objective(const std::vector<double>& parameters) const {
    const auto values = residual(parameters);
    double result = 0.0;
    for (std::size_t i = 0; i < values.size(); ++i) result += 0.5 * weight[i] * values[i] * values[i];
    return result;
  }

  double sum_squares(const std::vector<double>& parameters) const {
    const auto values = residual(parameters);
    double result = 0.0;
    for (std::size_t i = 0; i < values.size(); ++i) result += weight[i] * values[i] * values[i];
    return result;
  }

  std::vector<double> gradient(const std::vector<double>& parameters) const {
    auto values = residual(parameters);
    for (std::size_t i = 0; i < values.size(); ++i) values[i] *= weight[i];
    return op.adjoint(values);
  }

  std::vector<double> hessian_vector_product(const std::vector<double>& vector) const {
    return rmatvec(matvec(vector));
  }
};

struct LsqrResult {
  std::vector<double> solution;
  std::size_t iterations = 0;
  double residual_norm = 0.0;
  bool converged = false;
};

LsqrResult lsqr(const WeightedProblem& problem,
                const std::vector<double>& target,
                std::size_t max_iterations,
                double tolerance) {
  LsqrResult result;
  result.solution.assign(problem.op.parameter_count(), 0.0);
  auto u = target;
  const double beta = norm(u);
  result.residual_norm = beta;
  if (beta == 0.0) {
    result.converged = true;
    return result;
  }
  for (auto& value : u) value /= beta;
  auto v = problem.rmatvec(u);
  double alpha = norm(v);
  if (alpha == 0.0) {
    result.converged = true;
    return result;
  }
  for (auto& value : v) value /= alpha;
  auto w = v;
  double phi_bar = beta;
  double rho_bar = alpha;
  const double target_norm = beta;
  double operator_norm_squared = alpha * alpha;
  for (std::size_t iteration = 1; iteration <= max_iterations; ++iteration) {
    auto next_u = problem.matvec(v);
    for (std::size_t i = 0; i < next_u.size(); ++i) next_u[i] -= alpha * u[i];
    u = std::move(next_u);
    const double next_beta = norm(u);
    if (next_beta > 0.0) {
      for (auto& value : u) value /= next_beta;
    }
    auto next_v = problem.rmatvec(u);
    for (std::size_t i = 0; i < next_v.size(); ++i) next_v[i] -= next_beta * v[i];
    v = std::move(next_v);
    alpha = norm(v);
    if (alpha > 0.0) {
      for (auto& value : v) value /= alpha;
    }
    operator_norm_squared += alpha * alpha + next_beta * next_beta;
    const double rho = std::hypot(rho_bar, next_beta);
    if (rho == 0.0) break;
    const double c = rho_bar / rho;
    const double s = next_beta / rho;
    const double theta = s * alpha;
    rho_bar = -c * alpha;
    const double phi = c * phi_bar;
    phi_bar = s * phi_bar;
    for (std::size_t i = 0; i < result.solution.size(); ++i) {
      result.solution[i] += (phi / rho) * w[i];
    }
    for (std::size_t i = 0; i < w.size(); ++i) w[i] = v[i] - (theta / rho) * w[i];
    result.iterations = iteration;
    result.residual_norm = std::abs(phi_bar);
    // Paige-Saunders tests: a vanishing residual, or a residual orthogonal to the
    // range of the operator when the distances do not fit the tree exactly.
    const double normal_residual = result.residual_norm * alpha * std::abs(c);
    if (result.residual_norm <= tolerance * target_norm ||
        normal_residual <=
            tolerance * std::sqrt(operator_norm_squared) * result.residual_norm) {
      result.converged = true;
      break;
    }
  }
  return result;
}

std::vector<double> project_nonnegative(const std::vector<double>& values) {
  auto result = values;
  for (auto& value : result) value = std::max(0.0, value);
  return result;
}

double kkt_residual(const std::vector<double>& x, const std::vector<double>& gradient) {
  double result = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (x[i] > 1e-12) result = std::max(result, std::abs(gradient[i]));
    else result = std::max(result, std::max(0.0, -gradient[i]));
  }
  return result;
}

struct NonnegativeResult {
  std::vector<double> solution;
  std::size_t iterations = 0;
  double kkt = 0.0;
  bool converged = false;
};

// Upper bound on the rounding error of each component of the gradient at x. With
// weights spanning many orders of magnitude this can exceed any fixed tolerance.
std::vector<double> gradient_rounding_bound(const WeightedProblem& problem,
                                            const std::vector<double>& x) {
  auto bound = problem.op.forward_error_bound(x);
  for (std::size_t i = 0; i < bound.size(); ++i) {
    bound[i] = problem.weight[i] *
               (bound[i] + std::numeric_limits<double>::epsilon() * problem.observed[i]);
  }
  return problem.op.adjoint(bound);
}

// Weighted least squares on the parameters selected by `factor`, starting from x.
// The others, and those the observations do not determine, keep their value in x.
// Refinement uses the matrix-free gradient and stops once it no longer contracts.
std::vector<double> solve_free_set(const WeightedProblem& problem,
                                   const SubmatrixCholesky& factor,
                                   std::vector<double> x) {
  double previous = std::numeric_limits<double>::infinity();
  for (;;) {
    const auto step = factor.solve(problem.gradient(x));
    double size = 0.0;
    for (const double value : step) size = std::max(size, std::abs(value));
    if (!(size < 0.5 * previous)) return x;
    for (std::size_t i = 0; i < x.size(); ++i) x[i] -= step[i];
    if (size == 0.0) return x;
    previous = size;
  }
}

// Block principal pivoting for nonnegative least squares, with Murty's single
// exchange as the backup rule. That guarantees termination when the observations
// determine every parameter. Otherwise the search is limited to 3p steps, the
// customary Lawson-Hanson limit, and returns nothing if it has not finished.
std::optional<NonnegativeResult> active_set_nnls(const WeightedProblem& problem,
                                                 const std::vector<double>& initial,
                                                 std::size_t max_iterations) {
  const std::size_t p = problem.op.parameter_count();
  const auto normal = problem.op.normal_matrix(problem.weight);
  std::vector<bool> is_free(p, true);
  std::size_t best_infeasible = p + 1;
  int remaining_block_exchanges = 3;
  NonnegativeResult result;
  while (result.iterations < max_iterations) {
    ++result.iterations;
    std::vector<std::size_t> free;
    std::vector<double> start(p, 0.0);
    for (std::size_t i = 0; i < p; ++i) {
      if (!is_free[i]) continue;
      free.push_back(i);
      start[i] = std::max(0.0, initial[i]);
    }
    const SubmatrixCholesky factor(normal, p, std::move(free));
    if (!factor.full_rank() && result.iterations > 3 * p) return std::nullopt;
    result.solution = solve_free_set(problem, factor, std::move(start));
    const auto gradient = problem.gradient(result.solution);
    const auto rounding = gradient_rounding_bound(problem, result.solution);
    std::vector<std::size_t> infeasible;
    for (std::size_t i = 0; i < p; ++i) {
      if (is_free[i] ? result.solution[i] < 0.0 : gradient[i] < -rounding[i]) {
        infeasible.push_back(i);
      }
    }
    if (infeasible.empty()) {
      result.converged = true;
      return result;
    }
    if (infeasible.size() < best_infeasible) {
      best_infeasible = infeasible.size();
      remaining_block_exchanges = 3;
    } else if (remaining_block_exchanges > 0) {
      --remaining_block_exchanges;
    } else {
      infeasible = {infeasible.back()};
    }
    for (const auto i : infeasible) is_free[i] = !is_free[i];
  }
  result.solution = project_nonnegative(result.solution);
  return result;
}

NonnegativeResult projected_accelerated_gradient(const WeightedProblem& problem,
                                               std::vector<double> initial,
                                               std::size_t max_iterations,
                                               double kkt_tolerance) {
  NonnegativeResult result;
  initial = project_nonnegative(initial);
  if (initial.empty()) {
    result.solution = initial;
    result.converged = true;
    return result;
  }

  std::vector<double> direction(initial.size(), 1.0 / std::sqrt(static_cast<double>(initial.size())));
  double lipschitz = 0.0;
  for (int iteration = 0; iteration < 60; ++iteration) {
    auto next = problem.hessian_vector_product(direction);
    const double length = norm(next);
    if (length == 0.0) break;
    lipschitz = length;
    for (auto& value : next) value /= length;
    direction = std::move(next);
  }
  if (!(lipschitz > 0.0) || !std::isfinite(lipschitz)) lipschitz = 1.0;
  lipschitz *= 1.01;

  auto x = initial;
  auto y = x;
  double momentum = 1.0;
  double previous_objective = problem.objective(x);
  for (std::size_t iteration = 1; iteration <= max_iterations; ++iteration) {
    const auto gradient = problem.gradient(y);
    auto next = y;
    for (std::size_t i = 0; i < next.size(); ++i) next[i] -= gradient[i] / lipschitz;
    next = project_nonnegative(next);
    const double next_momentum = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * momentum * momentum));
    y = next;
    for (std::size_t i = 0; i < y.size(); ++i) {
      y[i] = next[i] + ((momentum - 1.0) / next_momentum) * (next[i] - x[i]);
    }
    momentum = next_momentum;
    x = std::move(next);
    result.iterations = iteration;

    const double current_objective = problem.objective(x);
    if (current_objective > previous_objective + 1e-14) {
      y = x;
      momentum = 1.0;
    }
    previous_objective = current_objective;

    if (iteration % 10 == 0 || iteration == max_iterations) {
      const auto current_gradient = problem.gradient(x);
      result.kkt = kkt_residual(x, current_gradient);
      const double scale = std::max(1.0, norm(current_gradient));
      if (result.kkt <= kkt_tolerance * scale) {
        result.converged = true;
        break;
      }
    }
  }
  const auto final_gradient = problem.gradient(x);
  result.kkt = kkt_residual(x, final_gradient);
  result.converged = result.converged ||
                     result.kkt <= kkt_tolerance * std::max(1.0, norm(final_gradient));
  result.solution = std::move(x);
  return result;
}

void validate_options(const FitOptions& options) {
  if (!(options.power > 0.0) || !std::isfinite(options.power)) {
    throw Error("Fitch-Margoliash power must be positive and finite");
  }
  if (!(options.zero_distance_epsilon > 0.0) || !std::isfinite(options.zero_distance_epsilon)) {
    throw Error("zero-distance epsilon must be positive and finite");
  }
  if (options.max_iterations == 0) throw Error("fit max_iterations must be positive");
  if (!(options.tolerance > 0.0) || !std::isfinite(options.tolerance)) {
    throw Error("fit tolerance must be positive and finite");
  }
  if (!(options.kkt_tolerance > 0.0) || !std::isfinite(options.kkt_tolerance)) {
    throw Error("fit KKT tolerance must be positive and finite");
  }
}

}  // namespace

namespace detail {

FitObservations collect_fit_observations(const Tree& tree,
                                         const DistanceMatrix& distances,
                                         const std::vector<std::string>& distance_labels,
                                         const FitOptions& options) {
  if (distance_labels.size() != distances.size()) {
    throw Error("distance label count does not match distance matrix");
  }
  std::map<std::string, std::size_t> distance_index;
  for (std::size_t i = 0; i < distance_labels.size(); ++i) {
    if (!distance_index.emplace(distance_labels[i], i).second) {
      throw Error("duplicate distance label: " + distance_labels[i]);
    }
  }
  if (distance_index.size() != tree.taxon_count()) {
    throw Error("tree and distance matrix must contain the same taxa");
  }
  FitObservations result;
  result.tree_to_distance.resize(tree.taxon_count());
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    const auto it = distance_index.find(tree.taxon_labels[i].value());
    if (it == distance_index.end()) throw Error("tree taxon missing from distance matrix");
    result.tree_to_distance[i] = it->second;
  }

  const std::size_t total_pairs = tree.taxon_count() * (tree.taxon_count() - 1) / 2;
  result.pairs.reserve(total_pairs);
  result.value.reserve(total_pairs);
  result.weight.reserve(total_pairs);
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    for (std::size_t j = i + 1; j < tree.taxon_count(); ++j) {
      const double raw = distances(result.tree_to_distance[i], result.tree_to_distance[j]);
      if (std::isnan(raw)) continue;
      if (!std::isfinite(raw)) throw Error("infinite distance cannot be fitted");
      if (raw < 0.0) throw Error("negative distance cannot be fitted");
      const double value = std::max(raw, options.zero_distance_epsilon);
      result.pairs.emplace_back(i, j);
      result.value.push_back(value);
      result.weight.push_back(options.objective == FitObjective::LeastSquares
                                  ? 1.0
                                  : 1.0 / std::pow(value, options.power));
    }
  }
  if (result.pairs.empty()) throw Error("no finite pairwise distances available for fitting");
  return result;
}

}  // namespace phylocore::detail

FitResult fit_branches(Tree& tree,
                       const DistanceMatrix& distances,
                       const std::vector<std::string>& distance_labels,
                       const FitOptions& options) {
  tree.validate();
  validate_options(options);
  const auto observations = detail::collect_fit_observations(tree, distances, distance_labels, options);
  const TreePathOperator op(tree, observations.pairs);
  const WeightedProblem problem(op, observations.value, observations.weight);

  FitResult result;
  result.observations = observations.pairs.size();
  const auto initial = op.initial_parameters();
  if (options.nonnegative) {
    auto solved = active_set_nnls(problem, initial, options.max_iterations);
    if (!solved) {
      solved = projected_accelerated_gradient(problem, initial, options.max_iterations,
                                              options.kkt_tolerance);
    }
    result.parameters = std::move(solved->solution);
    result.iterations = solved->iterations;
    result.converged = solved->converged;
  } else {
    const auto initial_prediction = op.forward(initial);
    auto target = observations.value;
    for (std::size_t i = 0; i < target.size(); ++i) {
      target[i] = problem.sqrt_weight[i] * (target[i] - initial_prediction[i]);
    }
    const auto solved = lsqr(problem, target, options.max_iterations, options.tolerance);
    result.parameters = initial;
    for (std::size_t i = 0; i < result.parameters.size(); ++i) {
      result.parameters[i] += solved.solution[i];
    }
    result.iterations = solved.iterations;
    result.converged = solved.converged;
  }

  result.branch_lengths = op.expand_parameters(result.parameters);
  result.objective = problem.objective(result.parameters);
  result.sum_squares = problem.sum_squares(result.parameters);
  for (std::size_t i = 0; i < observations.value.size(); ++i) {
    result.total_sum_squares +=
        observations.weight[i] * observations.value[i] * observations.value[i];
  }
  const auto gradient = problem.gradient(result.parameters);
  result.gradient_norm = norm(gradient);
  result.kkt_residual = options.nonnegative ? kkt_residual(result.parameters, gradient)
                                            : result.gradient_norm;
  op.apply(tree, result.parameters);
  tree.validate();
  return result;
}

struct FitSensitivity::State {
  Tree tree;
  std::size_t matrix_size = 0;
  detail::FitObservations observations;
  TreePathOperator op;
  // d(weight * residual)/d(distance) for each observation.
  std::vector<double> forcing;
  std::optional<SubmatrixCholesky> factor;
  std::size_t active = 0;
  std::size_t weakly_active = 0;

  State(const Tree& fitted_tree, const DistanceMatrix& distances,
        const std::vector<std::string>& distance_labels, const FitOptions& options)
      : tree(fitted_tree),
        matrix_size(distances.size()),
        observations(detail::collect_fit_observations(tree, distances, distance_labels, options)),
        op(tree, observations.pairs) {}

  std::pair<std::size_t, std::size_t> distance_index(std::size_t observation) const {
    const auto& [first, second] = observations.pairs[observation];
    return {observations.tree_to_distance[first], observations.tree_to_distance[second]};
  }
};

FitSensitivity::FitSensitivity(const Tree& fitted_tree,
                               const DistanceMatrix& distances,
                               const std::vector<std::string>& distance_labels,
                               const FitOptions& options) {
  fitted_tree.validate();
  validate_options(options);
  state_ = std::make_unique<State>(fitted_tree, distances, distance_labels, options);
  const auto& op = state_->op;
  const auto& observations = state_->observations;
  const WeightedProblem problem(op, observations.value, observations.weight);
  const auto parameters = op.initial_parameters();
  const auto residual = problem.residual(parameters);

  state_->forcing.resize(residual.size());
  for (std::size_t i = 0; i < residual.size(); ++i) {
    const auto [first, second] = state_->distance_index(i);
    if (distances(first, second) < options.zero_distance_epsilon) continue;  // clamped
    double weight_derivative = 0.0;
    if (options.objective == FitObjective::FitchMargoliash) {
      weight_derivative = -options.power * observations.weight[i] / observations.value[i];
    }
    state_->forcing[i] = observations.weight[i] - weight_derivative * residual[i];
  }

  const auto gradient = problem.gradient(parameters);
  const auto rounding = gradient_rounding_bound(problem, parameters);
  std::vector<std::size_t> free;
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    if (options.nonnegative && parameters[i] <= 0.0) {
      ++state_->active;
      if (gradient[i] <= rounding[i]) ++state_->weakly_active;
    } else {
      free.push_back(i);
    }
  }
  state_->factor.emplace(op.normal_matrix(observations.weight), parameters.size(),
                         std::move(free));
  if (!state_->factor->full_rank()) {
    throw Error("branch lengths are not identifiable from the observed distances");
  }
}

FitSensitivity::~FitSensitivity() = default;
FitSensitivity::FitSensitivity(FitSensitivity&&) noexcept = default;
FitSensitivity& FitSensitivity::operator=(FitSensitivity&&) noexcept = default;

std::vector<double> FitSensitivity::jvp(const DistanceMatrix& distance_tangent) const {
  if (distance_tangent.size() != state_->matrix_size) {
    throw Error("distance tangent size does not match the fitted distances");
  }
  auto values = state_->forcing;
  for (std::size_t i = 0; i < values.size(); ++i) {
    const auto [first, second] = state_->distance_index(i);
    values[i] *= distance_tangent(first, second);
  }
  return state_->op.expand_parameters(state_->factor->solve(state_->op.adjoint(values)));
}

DistanceMatrix FitSensitivity::vjp(const std::vector<double>& branch_cotangent) const {
  // reduce_gradient is the transpose of expand_parameters.
  const auto multiplier = state_->factor->solve(state_->op.reduce_gradient(branch_cotangent));
  const auto values = state_->op.forward(multiplier);
  DistanceMatrix result(state_->matrix_size);
  for (std::size_t i = 0; i < values.size(); ++i) {
    const auto [first, second] = state_->distance_index(i);
    result(first, second) = values[i] * state_->forcing[i];
  }
  return result;
}

std::size_t FitSensitivity::active_count() const { return state_->active; }
std::size_t FitSensitivity::weakly_active_count() const { return state_->weakly_active; }

}  // namespace phylocore
