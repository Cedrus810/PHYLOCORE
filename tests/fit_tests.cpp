#include "test_framework.hpp"
#include "tests.hpp"

#include <algorithm>
#include <random>

namespace phylocore_test {
namespace {

std::vector<std::string> fit_labels(std::size_t count) {
  std::vector<std::string> labels;
  for (std::size_t i = 0; i < count; ++i) labels.push_back("t" + std::to_string(i));
  return labels;
}

// Noisy distances around a random additive matrix. With `duplicate`, the last
// taxon is an exact copy of the first, as for identical sequences.
DistanceMatrix noisy_distances(std::size_t count, std::mt19937_64& rng, bool duplicate) {
  std::uniform_real_distribution<double> length(0.02, 0.3);
  std::normal_distribution<double> noise(0.0, 0.05);
  DistanceMatrix seed(count);
  for (std::size_t i = 0; i < count; ++i) {
    for (std::size_t j = i + 1; j < count; ++j) seed(i, j) = length(rng) + 0.1;
  }
  const auto tree = neighbor_joining(seed, fit_labels(count));
  DistanceMatrix result(count);
  for (std::size_t i = 0; i < count; ++i) {
    for (std::size_t j = i + 1; j < count; ++j) {
      const double path = path_length(tree, tree.taxon_node(i), tree.taxon_node(j));
      result(i, j) = std::max(0.01, path * (1.0 + noise(rng)));
    }
  }
  if (duplicate) {
    for (std::size_t i = 1; i + 1 < count; ++i) result(count - 1, i) = result(0, i);
    result(count - 1, 0) = 0.0;
  }
  return result;
}

double pair_weight(double distance, const FitOptions& options) {
  if (options.objective == FitObjective::LeastSquares) return 1.0;
  return std::pow(std::max(distance, options.zero_distance_epsilon), -options.power);
}

// Exhaustive NNLS oracle: solve every free set with dense elimination in long
// double and keep the best feasible objective.
double exhaustive_nnls_ssq(const Tree& tree, const DistanceMatrix& distances,
                           const FitOptions& options) {
  TreePathOperator op(tree);
  const std::size_t p = op.parameter_count();
  std::vector<std::vector<double>> columns;
  for (std::size_t k = 0; k < p; ++k) {
    std::vector<double> unit(p, 0.0);
    unit[k] = 1.0;
    columns.push_back(op.forward(unit));
  }
  std::vector<double> observed;
  std::vector<double> weight;
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    for (std::size_t j = i + 1; j < tree.taxon_count(); ++j) {
      observed.push_back(std::max(distances(i, j), options.zero_distance_epsilon));
      weight.push_back(pair_weight(distances(i, j), options));
    }
  }
  long double best = std::numeric_limits<long double>::infinity();
  for (std::size_t mask = 0; mask < (std::size_t{1} << p); ++mask) {
    std::vector<std::size_t> free;
    for (std::size_t k = 0; k < p; ++k) {
      if ((mask >> k) & 1U) free.push_back(k);
    }
    const std::size_t m = free.size();
    std::vector<std::vector<long double>> system(m, std::vector<long double>(m + 1, 0.0L));
    for (std::size_t r = 0; r < m; ++r) {
      for (std::size_t q = 0; q < observed.size(); ++q) {
        const long double scaled = static_cast<long double>(weight[q]) * columns[free[r]][q];
        for (std::size_t c = 0; c < m; ++c) system[r][c] += scaled * columns[free[c]][q];
        system[r][m] += scaled * observed[q];
      }
    }
    for (std::size_t k = 0; k < m; ++k) {
      std::size_t pivot = k;
      for (std::size_t r = k + 1; r < m; ++r) {
        if (std::abs(system[r][k]) > std::abs(system[pivot][k])) pivot = r;
      }
      std::swap(system[k], system[pivot]);
      for (std::size_t r = 0; r < m; ++r) {
        if (r == k) continue;
        const long double factor = system[r][k] / system[k][k];
        for (std::size_t c = k; c <= m; ++c) system[r][c] -= factor * system[k][c];
      }
    }
    std::vector<long double> x(p, 0.0L);
    bool feasible = true;
    for (std::size_t k = 0; k < m; ++k) {
      x[free[k]] = system[k][m] / system[k][k];
      if (x[free[k]] < 0.0L) feasible = false;
    }
    if (!feasible) continue;
    long double ssq = 0.0L;
    for (std::size_t q = 0; q < observed.size(); ++q) {
      long double residual = -static_cast<long double>(observed[q]);
      for (std::size_t k = 0; k < p; ++k) residual += x[k] * columns[k][q];
      ssq += weight[q] * residual * residual;
    }
    best = std::min(best, ssq);
  }
  return static_cast<double>(best);
}

double inner_product(const DistanceMatrix& a, const DistanceMatrix& b) {
  double result = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    for (std::size_t j = i + 1; j < a.size(); ++j) result += a(i, j) * b(i, j);
  }
  return result;
}

}  // namespace

void test_normal_matrix() {
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> unit(0.1, 2.0);
  for (const bool rooted : {false, true}) {
    const auto matrix = noisy_distances(9, rng, false);
    const auto labels = fit_labels(9);
    const auto tree = rooted ? upgma(matrix, labels) : neighbor_joining(matrix, labels);
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    std::vector<double> weights;
    for (std::size_t i = 0; i < 9; ++i) {
      for (std::size_t j = i + 1; j < 9; ++j) {
        if ((i + j) % 5 == 0) continue;
        pairs.emplace_back(i, j);
        weights.push_back(unit(rng));
      }
    }
    const TreePathOperator op(tree, pairs);
    const std::size_t p = op.parameter_count();
    const auto normal = op.normal_matrix(weights);
    check(normal.size() == p * p, "normal matrix size");
    for (std::size_t c = 0; c < p; ++c) {
      std::vector<double> basis(p, 0.0);
      basis[c] = 1.0;
      auto column = op.forward(basis);
      for (std::size_t q = 0; q < column.size(); ++q) column[q] *= weights[q];
      const auto expected = op.adjoint(column);
      for (std::size_t r = 0; r < p; ++r) {
        check(near(normal[r * p + c], expected[r], 1e-12), "normal matrix equals A^T W A");
      }
    }
  }
}

void test_nonnegative_fit_oracle() {
  std::mt19937_64 rng(17);
  const auto labels = fit_labels(6);
  std::size_t constrained_cases = 0;
  for (int trial = 0; trial < 12; ++trial) {
    const bool duplicate = trial % 2 == 1;
    const auto distances = noisy_distances(6, rng, duplicate);
    // An unrelated topology drives several branches to the zero bound.
    const auto other = noisy_distances(6, rng, false);
    for (const auto& source : {distances, other}) {
      auto tree = neighbor_joining(source, labels);
      for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
        FitOptions options;
        options.objective = objective;
        const double expected = exhaustive_nnls_ssq(tree, distances, options);
        auto fitted = tree;
        const auto result = fit_branches(fitted, distances, labels, options);
        check(result.converged, "nonnegative fit converges");
        check(near(result.sum_squares, expected, 1e-8 * std::max(1.0, expected)),
              "nonnegative fit matches exhaustive active-set oracle");
        for (const double length : result.branch_lengths) {
          check(length >= 0.0, "nonnegative fit has no negative branch");
        }
        if (std::count(result.parameters.begin(), result.parameters.end(), 0.0) > 0) {
          ++constrained_cases;
        }
      }
    }
  }
  check(constrained_cases > 10, "oracle covers active constraints");
}

void test_fit_convergence_on_noisy_data() {
  std::mt19937_64 rng(23);
  for (const bool duplicate : {false, true}) {
    const auto labels = fit_labels(30);
    const auto distances = noisy_distances(30, rng, duplicate);
    for (const auto method : {BuildMethod::Nj, BuildMethod::Upgma}) {
      const auto tree = build_tree(distances, labels, method);
      for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
        for (const bool nonnegative : {false, true}) {
          FitOptions options;
          options.objective = objective;
          options.nonnegative = nonnegative;
          auto fitted = tree;
          const auto result = fit_branches(fitted, distances, labels, options);
          const std::string name = std::string(nonnegative ? "nonnegative" : "unconstrained") +
              (objective == FitObjective::LeastSquares ? " LS" : " FM") +
              (duplicate ? " fit with duplicate taxa" : " fit");
          check(result.converged, name + " converges on noisy distances");
          check(result.iterations < options.max_iterations, name + " stops early");
        }
      }
    }
  }
}

void test_unidentifiable_fit() {
  // Only two of six pairs are observed, so the normal matrix is singular.
  const std::vector<std::string> labels{"a", "b", "c", "d"};
  DistanceMatrix distances(4, std::numeric_limits<double>::quiet_NaN());
  for (std::size_t i = 0; i < 4; ++i) distances(i, i) = 0.0;
  distances(0, 1) = 1.0;
  distances(2, 3) = 3.0;
  for (const bool nonnegative : {false, true}) {
    auto tree = four_taxon_tree(labels, "ab");
    FitOptions options;
    options.objective = FitObjective::LeastSquares;
    options.nonnegative = nonnegative;
    const auto result = fit_branches(tree, distances, labels, options);
    check(result.converged, "unidentifiable fit still converges");
    check(near(path_length(tree, 0, 1), 1.0, 1e-7) && near(path_length(tree, 2, 3), 3.0, 1e-7),
          "unidentifiable fit reproduces the observed pairs");
    expect_throw([&] { FitSensitivity(tree, distances, labels, options); },
                 "sensitivity of an unidentifiable fit");
  }
}

void test_fit_sensitivity() {
  std::mt19937_64 rng(31);
  std::normal_distribution<double> normal;
  const std::size_t n = 8;
  const auto labels = fit_labels(n);
  std::size_t cases_with_active_branches = 0;
  for (int trial = 0; trial < 4; ++trial) {
    auto distances = noisy_distances(n, rng, false);
    if (trial % 2 == 1) distances(1, 4) = std::numeric_limits<double>::quiet_NaN();
    const auto topology_source = noisy_distances(n, rng, false);
    for (const bool rooted : {false, true}) {
      const auto tree = rooted ? upgma(topology_source, labels)
                               : neighbor_joining(topology_source, labels);
      for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
        for (const bool nonnegative : {false, true}) {
          FitOptions options;
          options.objective = objective;
          options.nonnegative = nonnegative;
          auto fitted = tree;
          (void)fit_branches(fitted, distances, labels, options);
          const FitSensitivity sensitivity(fitted, distances, labels, options);
          if (sensitivity.active_count() > 0) ++cases_with_active_branches;

          DistanceMatrix tangent(n);
          for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) tangent(i, j) = 0.1 * normal(rng);
          }
          const auto derivative = sensitivity.jvp(tangent);

          constexpr double step = 1e-6;
          auto plus = distances;
          auto minus = distances;
          for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
              plus(i, j) += step * tangent(i, j);
              minus(i, j) -= step * tangent(i, j);
            }
          }
          auto plus_tree = fitted;
          auto minus_tree = fitted;
          options.tolerance = 1e-14;
          const auto up = fit_branches(plus_tree, plus, labels, options);
          const auto down = fit_branches(minus_tree, minus, labels, options);
          for (std::size_t e = 0; e < derivative.size(); ++e) {
            const double finite =
                (up.branch_lengths[e] - down.branch_lengths[e]) / (2.0 * step);
            check(near(derivative[e], finite, 1e-6), "fit JVP matches finite differences");
          }

          std::vector<double> cotangent(derivative.size());
          for (auto& value : cotangent) value = normal(rng);
          const auto pullback = sensitivity.vjp(cotangent);
          double left = 0.0;
          for (std::size_t e = 0; e < derivative.size(); ++e) left += cotangent[e] * derivative[e];
          check(near(left, inner_product(pullback, tangent), 1e-10),
                "fit VJP is the transpose of the JVP");
          if (trial % 2 == 1) {
            check(pullback(1, 4) == 0.0, "missing distance has zero gradient");
          }
        }
      }
    }
  }
  check(cases_with_active_branches > 0, "sensitivity covers active constraints");
}

void test_fit_with_missing_distances() {
  std::mt19937_64 rng(61);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  const std::size_t n = 14;
  const auto labels = fit_labels(n);
  for (const double missing : {0.1, 0.4, 0.8}) {
    for (int trial = 0; trial < 15; ++trial) {
      DistanceMatrix distances(n);
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) distances(i, j) = 0.2 + unit(rng);
      }
      auto tree = neighbor_joining(distances, labels);
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
          if (unit(rng) < missing) distances(i, j) = std::numeric_limits<double>::quiet_NaN();
        }
      }
      const auto result = fit_branches(tree, distances, labels);
      check(result.converged, "fit with missing distances converges");
      // The objective is convex, so a KKT point at rounding level is a global optimum.
      check(result.kkt_residual < 1e-11, "fit with missing distances is exact");
      for (const double length : result.branch_lengths) {
        check(length >= 0.0, "fit with missing distances has no negative branch");
      }
    }
  }

  // One observed pair of identical taxa deep in the tree: its weight is 1e12 and
  // the root distances are much larger than the observed path.
  {
    Tree deep;
    for (const auto* label : {"a", "b", "c", "d"}) deep.add_taxon(label);
    for (int i = 0; i < 3; ++i) deep.add_internal_node();
    deep.add_edge(4, 1, 0.14358662007328105);
    deep.add_edge(4, 3, 0.14358662007328105);
    deep.add_edge(5, 0, 0.27360993881563395);
    deep.add_edge(5, 4, 0.1300233187423529);
    deep.add_edge(6, 2, 0.31440330714054121);
    deep.add_edge(6, 5, 0.040793368324907264);
    deep.root = 6;
    DistanceMatrix single(4, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < 4; ++i) single(i, i) = 0.0;
    single(1, 3) = 0.0;
    const auto result = fit_branches(deep, single, {"a", "b", "c", "d"});
    check(result.converged && result.iterations < 100,
          "fit of a single zero distance is solved directly");
  }

  // Branches that no observed path constrains keep their input lengths.
  auto tree = four_taxon_tree({"a", "b", "c", "d"}, "ab");
  tree.edges[0].length = 0.7;
  DistanceMatrix distances(4, std::numeric_limits<double>::quiet_NaN());
  for (std::size_t i = 0; i < 4; ++i) distances(i, i) = 0.0;
  distances(0, 1) = 1.0;
  distances(2, 3) = 3.0;
  (void)fit_branches(tree, distances, {"a", "b", "c", "d"});
  check(near(tree.edges[0].length, 0.7), "unobserved branch keeps its input length");
}

}  // namespace phylocore_test
