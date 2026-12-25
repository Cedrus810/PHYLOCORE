#include "test_framework.hpp"
#include "tests.hpp"

#include <array>
#include <random>

namespace phylocore_test {

void test_path_operator() {
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  const auto tree = four_taxon_tree(labels, "ab");
  TreePathOperator op(tree);
  check(op.parameter_count() == tree.edges.size(), "unrooted operator parameter count");
  check(op.pair_count() == 6, "operator pair count");
  for (std::size_t edge = 0; edge < tree.edges.size(); ++edge) {
    check(op.parameter_for_edge(edge) == static_cast<int>(edge),
          "unrooted edge maps to its parameter");
  }
  expect_throw([&] { (void)op.parameter_for_edge(tree.edges.size()); },
               "edge parameter mapping rejects out-of-range edge");

  const auto initial = op.initial_parameters();
  const auto predicted = op.forward(initial);
  std::size_t cursor = 0;
  for (std::size_t i = 0; i < labels.size(); ++i) {
    for (std::size_t j = i + 1; j < labels.size(); ++j) {
      check(near(predicted[cursor], path_length(tree, tree.taxon_node(i), tree.taxon_node(j))),
            "operator forward matches explicit tree path");
      ++cursor;
    }
  }

  std::vector<double> x{0.2, -0.1, 0.3, 0.4, -0.2};
  std::vector<double> y{0.5, 0.6, -0.3, 0.1, 0.2, -0.4};
  const auto ax = op.forward(x);
  const auto aty = op.adjoint(y);
  double left = 0.0;
  double right = 0.0;
  for (std::size_t i = 0; i < ax.size(); ++i) left += ax[i] * y[i];
  for (std::size_t i = 0; i < x.size(); ++i) right += x[i] * aty[i];
  check(near(left, right, 1e-12), "operator adjoint inner-product identity");

  const auto atax = op.hessian_vector_product(x, x);
  double hvp_left = 0.0;
  double hvp_right = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i) hvp_left += x[i] * atax[i];
  for (const double value : ax) hvp_right += value * value;
  check(near(hvp_left, hvp_right, 1e-12), "operator HVP matches A^T A");

  Tree rooted;
  rooted.add_taxon("a");
  rooted.add_taxon("b");
  rooted.add_taxon("c");
  const int root = rooted.add_internal_node();
  const int internal = rooted.add_internal_node();
  rooted.add_edge(root, internal, 1.2);
  rooted.add_edge(internal, rooted.taxon_node(0), 0.3);
  rooted.add_edge(internal, rooted.taxon_node(1), 0.4);
  rooted.add_edge(root, rooted.taxon_node(2), 0.5);
  rooted.root = root;
  rooted.validate();

  TreePathOperator rooted_op(rooted);
  check(rooted_op.parameter_count() == rooted.edges.size() - 1,
        "degree-2 root removes one unidentifiable parameter");
  check(rooted_op.parameter_for_edge(3) == -1,
        "dependent root edge has no independent parameter");
  const auto rooted_initial = rooted_op.initial_parameters();
  const auto rooted_predicted = rooted_op.forward(rooted_initial);
  cursor = 0;
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = i + 1; j < 3; ++j) {
      check(near(rooted_predicted[cursor],
                 path_length(rooted, rooted.taxon_node(i), rooted.taxon_node(j))),
            "degree-2 root preserves pairwise paths");
      ++cursor;
    }
  }
  const auto expanded = rooted_op.expand_parameters(rooted_initial);
  check(near(expanded[0], expanded[3], 1e-12), "degree-2 root edges share fitted length");
  rooted_op.apply(rooted, rooted_initial);
  check(near(rooted.edges[0].length, rooted.edges[3].length, 1e-12),
        "degree-2 root apply equalizes serial edges");
}

void test_sparse_path_operator() {
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  const auto tree = four_taxon_tree(labels, "ab");
  const std::vector<std::pair<std::size_t, std::size_t>> pairs{{0, 1}, {0, 2}, {2, 3}};
  TreePathOperator op(tree, pairs);
  check(op.pair_count() == pairs.size(), "sparse operator pair count");
  const auto parameters = op.initial_parameters();
  const auto predicted = op.forward(parameters);
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    check(near(predicted[i],
               path_length(tree, tree.taxon_node(pairs[i].first),
                           tree.taxon_node(pairs[i].second))),
          "sparse operator forward matches selected tree path");
  }

  std::vector<double> direction{0.2, -0.1, 0.3, 0.4, -0.2};
  std::vector<double> values{0.5, -0.3, 0.7};
  const auto ax = op.forward(direction);
  const auto aty = op.adjoint(values);
  double left = 0.0;
  double right = 0.0;
  for (std::size_t i = 0; i < ax.size(); ++i) left += ax[i] * values[i];
  for (std::size_t i = 0; i < direction.size(); ++i) right += direction[i] * aty[i];
  check(near(left, right, 1e-12), "sparse operator adjoint inner-product identity");

  const auto hvp = op.hessian_vector_product(direction, direction);
  double hvp_left = 0.0;
  double hvp_right = 0.0;
  for (std::size_t i = 0; i < direction.size(); ++i) hvp_left += direction[i] * hvp[i];
  for (const double value : ax) hvp_right += value * value;
  check(near(hvp_left, hvp_right, 1e-12), "sparse operator HVP identity");

  expect_throw([&] { TreePathOperator invalid(tree, {{1, 0}}); },
               "sparse operator rejects reversed pair");
  expect_throw([&] { TreePathOperator invalid(tree, {{0, 4}}); },
               "sparse operator rejects out-of-range pair");
}

void test_finite_difference_gradient() {
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  const auto tree = four_taxon_tree(labels, "ab");
  TreePathOperator op(tree);
  std::vector<double> parameters{0.2, -0.1, 0.3, 0.4, -0.2};
  std::vector<double> direction{0.3, 0.1, -0.2, 0.25, 0.15};
  std::vector<double> observed(op.pair_count());
  for (std::size_t i = 0; i < observed.size(); ++i) observed[i] = 0.4 + 0.1 * i;
  std::vector<double> weights(op.pair_count());
  for (std::size_t i = 0; i < weights.size(); ++i) weights[i] = 0.5 + 0.2 * i;

  auto objective = [&](const std::vector<double>& values) {
    const auto prediction = op.forward(values);
    double result = 0.0;
    for (std::size_t i = 0; i < prediction.size(); ++i) {
      const double residual = prediction[i] - observed[i];
      result += 0.5 * weights[i] * residual * residual;
    }
    return result;
  };
  auto gradient = [&](const std::vector<double>& values) {
    auto residual = op.forward(values);
    for (std::size_t i = 0; i < residual.size(); ++i) {
      residual[i] = weights[i] * (residual[i] - observed[i]);
    }
    return op.adjoint(residual);
  };
  auto hessian_vector = [&](const std::vector<double>& values) {
    auto forward = op.forward(values);
    for (std::size_t i = 0; i < forward.size(); ++i) forward[i] *= weights[i];
    return op.adjoint(forward);
  };

  constexpr double epsilon = 1e-6;
  auto plus = parameters;
  auto minus = parameters;
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    plus[i] += epsilon * direction[i];
    minus[i] -= epsilon * direction[i];
  }
  const double finite_difference =
      (objective(plus) - objective(minus)) / (2.0 * epsilon);
  const auto analytic_gradient = gradient(parameters);
  double directional_derivative = 0.0;
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    directional_derivative += analytic_gradient[i] * direction[i];
  }
  check(near(finite_difference, directional_derivative, 1e-7),
        "WLS directional derivative matches finite difference");

  const auto plus_gradient = gradient(plus);
  const auto minus_gradient = gradient(minus);
  const auto analytic_hvp = hessian_vector(direction);
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    const double finite_hvp = (plus_gradient[i] - minus_gradient[i]) / (2.0 * epsilon);
    check(near(finite_hvp, analytic_hvp[i], 1e-7),
          "WLS HVP matches finite-difference gradient");
  }
}

void test_fit_branches() {
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  DistanceMatrix distances(4);
  const double values[4][4] = {{0, 2, 4, 4}, {2, 0, 4, 4}, {4, 4, 0, 2}, {4, 4, 2, 0}};
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = 0; j < 4; ++j) distances(i, j) = values[i][j];
  }

  for (const bool nonnegative : {false, true}) {
    auto tree = four_taxon_tree(labels, "ab");
    for (auto& edge : tree.edges) edge.length = 0.25;
    FitOptions options;
    options.objective = FitObjective::LeastSquares;
    options.nonnegative = nonnegative;
    options.max_iterations = 20000;
    options.tolerance = 1e-12;
    options.kkt_tolerance = 1e-9;
    const auto result = fit_branches(tree, distances, {"d", "c", "b", "a"}, options);
    check(result.observations == 6, "fit observation count");
    check(result.sum_squares < 1e-16, "fit recovers additive distances exactly");
    check(result.converged, "fit reports convergence");
    check(result.kkt_residual < 1e-7, "fit KKT residual is small");
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t j = i + 1; j < 4; ++j) {
        check(near(path_length(tree, tree.taxon_node(i), tree.taxon_node(j)), distances(i, j), 1e-8),
              "fitted tree path matches observed distance");
      }
    }
    if (nonnegative) {
      for (const double length : result.branch_lengths) check(length >= 0.0, "NNLS branch is nonnegative");
    }
  }

  auto missing_tree = four_taxon_tree(labels, "ab");
  for (auto& edge : missing_tree.edges) edge.length = 0.25;
  auto missing_distances = distances;
  missing_distances(2, 3) = std::numeric_limits<double>::quiet_NaN();
  FitOptions missing_options;
  missing_options.objective = FitObjective::LeastSquares;
  missing_options.nonnegative = false;
  missing_options.max_iterations = 20000;
  missing_options.tolerance = 1e-12;
  const auto missing_result = fit_branches(missing_tree, missing_distances, labels, missing_options);
  check(missing_result.observations == 5, "fit skips NaN observations");
  check(missing_result.sum_squares < 1e-16, "fit with one missing observation remains exact");

  Tree star;
  star.add_taxon("a");
  star.add_taxon("b");
  star.add_taxon("c");
  const int root = star.add_internal_node();
  star.add_edge(root, star.taxon_node(0), 0.1);
  star.add_edge(root, star.taxon_node(1), 0.1);
  star.add_edge(root, star.taxon_node(2), 0.1);
  star.root = root;
  star.validate();
  DistanceMatrix star_distances(3);
  star_distances(0, 1) = 1.0;
  star_distances(0, 2) = 1.0;
  star_distances(1, 2) = 3.0;
  FitOptions nnls_options;
  nnls_options.objective = FitObjective::LeastSquares;
  nnls_options.nonnegative = true;
  nnls_options.max_iterations = 30000;
  nnls_options.tolerance = 1e-12;
  nnls_options.kkt_tolerance = 1e-9;
  const auto nnls = fit_branches(star, star_distances, {"a", "b", "c"}, nnls_options);
  check(near(nnls.branch_lengths[0], 0.0, 1e-6), "NNLS activates zero branch");
  check(near(nnls.branch_lengths[1], 4.0 / 3.0, 1e-6), "NNLS second branch");
  check(near(nnls.branch_lengths[2], 4.0 / 3.0, 1e-6), "NNLS third branch");
  check(near(nnls.sum_squares, 1.0 / 3.0, 1e-8), "NNLS constrained objective");
  check(nnls.kkt_residual < 1e-6, "NNLS KKT residual");
}

namespace {

Tree rooted_four_taxon_tree() {
  Tree tree;
  for (const auto* label : {"a", "b", "c", "d"}) tree.add_taxon(label);
  const int root = tree.add_internal_node();
  const int left = tree.add_internal_node();
  const int right = tree.add_internal_node();
  tree.add_edge(root, left, 0.5);
  tree.add_edge(root, right, 1.5);
  tree.add_edge(left, tree.taxon_node(0), 1.0);
  tree.add_edge(left, tree.taxon_node(1), 2.0);
  tree.add_edge(right, tree.taxon_node(2), 3.0);
  tree.add_edge(right, tree.taxon_node(3), 4.0);
  tree.root = root;
  tree.validate();
  return tree;
}

}  // namespace

void test_rooted_operator_adjoint() {
  const auto tree = rooted_four_taxon_tree();
  TreePathOperator op(tree);
  const std::vector<double> y{0.5, 0.6, -0.3, 0.1, 0.2, -0.4};
  const auto aty = op.adjoint(y);
  for (std::size_t parameter = 0; parameter < op.parameter_count(); ++parameter) {
    std::vector<double> unit(op.parameter_count(), 0.0);
    unit[parameter] = 1.0;
    const auto column = op.forward(unit);
    double expected = 0.0;
    for (std::size_t i = 0; i < y.size(); ++i) expected += column[i] * y[i];
    check(near(aty[parameter], expected, 1e-12),
          "degree-2 root adjoint matches explicit matrix transpose");
  }
}

void test_unconstrained_fit_noisy_distances() {
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  DistanceMatrix distances(4);
  distances(0, 1) = 0.31;
  distances(0, 2) = 0.72;
  distances(0, 3) = 0.78;
  distances(1, 2) = 0.69;
  distances(1, 3) = 0.90;
  distances(2, 3) = 0.41;

  for (const bool rooted : {false, true}) {
    for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
      const std::string name = std::string(rooted ? "rooted " : "unrooted ") +
          (objective == FitObjective::LeastSquares ? "LS" : "FM");
      FitOptions options;
      options.objective = objective;
      auto constrained_tree = rooted ? rooted_four_taxon_tree() : four_taxon_tree(labels, "ab");
      auto free_tree = constrained_tree;
      options.nonnegative = true;
      const auto constrained = fit_branches(constrained_tree, distances, labels, options);
      options.nonnegative = false;
      const auto free = fit_branches(free_tree, distances, labels, options);
      check(free.sum_squares > 1e-6, name + " fit has a nonzero residual");
      check(free.gradient_norm < 1e-9, name + " unconstrained fit is stationary");
      check(free.sum_squares <= constrained.sum_squares + 1e-9,
            name + " unconstrained fit is no worse than the nonnegative fit");
    }
  }
}

}  // namespace phylocore_test
