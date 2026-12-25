#include "test_framework.hpp"
#include "tests.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <random>
#include <set>

namespace phylocore_test {
namespace {

std::vector<std::string> search_labels(std::size_t count) {
  std::vector<std::string> labels;
  for (std::size_t i = 0; i < count; ++i) labels.push_back("t" + std::to_string(i));
  return labels;
}

DistanceMatrix random_distances(std::size_t count, std::mt19937_64& rng) {
  std::uniform_real_distribution<double> value(0.2, 1.0);
  DistanceMatrix result(count);
  for (std::size_t i = 0; i < count; ++i) {
    for (std::size_t j = i + 1; j < count; ++j) result(i, j) = value(rng);
  }
  return result;
}

DistanceMatrix path_distances(const Tree& tree) {
  DistanceMatrix result(tree.taxon_count());
  for (std::size_t i = 0; i < tree.taxon_count(); ++i) {
    for (std::size_t j = i + 1; j < tree.taxon_count(); ++j) {
      result(i, j) = path_length(tree, tree.taxon_node(i), tree.taxon_node(j));
    }
  }
  return result;
}

std::set<std::vector<std::uint64_t>> split_set(const Tree& tree) {
  std::set<std::vector<std::uint64_t>> result;
  for (const auto& split : extract_splits(tree)) result.insert(split.mask);
  return result;
}

// Every unrooted binary topology on the labels, by stepwise taxon insertion.
std::vector<Tree> all_topologies(std::size_t count) {
  using Edges = std::vector<std::pair<int, int>>;  // internal nodes are >= count
  const int n = static_cast<int>(count);
  std::vector<Edges> partial{{{0, n}, {1, n}, {2, n}}};
  for (int taxon = 3; taxon < n; ++taxon) {
    std::vector<Edges> next;
    for (const auto& edges : partial) {
      for (std::size_t e = 0; e < edges.size(); ++e) {
        auto extended = edges;
        const int node = n + taxon - 2;
        const auto [u, v] = extended[e];
        extended[e] = {u, node};
        extended.push_back({node, v});
        extended.push_back({node, taxon});
        next.push_back(std::move(extended));
      }
    }
    partial = std::move(next);
  }
  std::vector<Tree> result;
  for (const auto& edges : partial) {
    Tree tree;
    for (const auto& label : search_labels(count)) tree.add_taxon(label);
    for (int i = 0; i < n - 2; ++i) tree.add_internal_node();
    for (const auto& [u, v] : edges) tree.add_edge(u, v, 0.1);
    tree.root = n;
    tree.validate();
    result.push_back(std::move(tree));
  }
  return result;
}

}  // namespace

void test_unroot() {
  std::mt19937_64 rng(41);
  const auto labels = search_labels(7);
  const auto rooted = upgma(random_distances(7, rng), labels);
  const auto unrooted = unroot(rooted);
  check(unrooted.edges.size() + 1 == rooted.edges.size(), "unroot removes one edge");
  check(unrooted.adjacency[unrooted.root].size() == 3, "unrooted tree has a trifurcating root");
  check(split_set(unrooted) == split_set(rooted), "unroot keeps the topology");
  check(near(weighted_rf_distance(rooted, unrooted).distance, 0.0), "unroot keeps the lengths");
  for (std::size_t i = 0; i < 7; ++i) {
    check(unrooted.taxon_labels[i] == rooted.taxon_labels[i], "unroot keeps taxon IDs");
  }
  const auto pair = unroot(upgma(random_distances(2, rng), search_labels(2)));
  check(pair.taxon_count() == 2, "unroot accepts a two-taxon tree");

  Tree chain;  // a - (root) - b - c, where b is a labeled internal node
  for (const auto* label : {"a", "b", "c"}) chain.add_taxon(label);
  chain.root = chain.add_internal_node();
  chain.add_edge(0, chain.root, 1.0);
  chain.add_edge(chain.root, 1, 2.0);
  chain.add_edge(1, 2, 4.0);
  const auto contracted = unroot(chain);
  check(contracted.edges.size() == 2 && near(path_length(contracted, 0, 2), 7.0),
        "unroot handles a tree without unlabeled internal nodes");
}

void test_nni_neighborhood() {
  std::mt19937_64 rng(43);
  for (const std::size_t n : {4, 5, 9}) {
    const auto tree = neighbor_joining(random_distances(n, rng), search_labels(n));
    const auto moves = nni_moves(tree);
    check(moves.size() == 2 * (n - 3), "binary tree has 2(n-3) NNI neighbors");
    std::set<std::set<std::vector<std::uint64_t>>> distinct;
    for (const auto& move : moves) {
      const auto neighbor = apply_nni(tree, move);
      neighbor.validate();
      check(near(rf_distance(tree, neighbor).distance, 2.0), "NNI changes exactly one split");
      distinct.insert(split_set(neighbor));
    }
    check(distinct.size() == moves.size(), "NNI neighbors are distinct");
  }
  Tree star;
  for (const auto& label : search_labels(5)) star.add_taxon(label);
  star.root = star.add_internal_node();
  for (int i = 0; i < 5; ++i) star.add_edge(star.root, i, 1.0);
  check(nni_moves(star).empty(), "star tree has no NNI move");
  expect_throw([&] { apply_nni(star, {0, 0}); }, "NNI across a terminal edge");
}

void test_nni_search_recovers_additive_tree() {
  std::mt19937_64 rng(47);
  std::uniform_real_distribution<double> length(0.05, 0.5);
  const auto labels = search_labels(10);
  for (int trial = 0; trial < 5; ++trial) {
    auto truth = neighbor_joining(random_distances(10, rng), labels);
    for (auto& edge : truth.edges) edge.length = length(rng);
    const auto distances = path_distances(truth);
    const auto moves = nni_moves(truth);
    if (moves.empty()) continue;
    const auto start = apply_nni(truth, moves[static_cast<std::size_t>(trial) % moves.size()]);
    for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
      FitOptions options;
      options.objective = objective;
      const auto result = nni_search(start, distances, labels, options);
      check(result.local_optimum && result.accepted_moves == 1,
            "one interchange recovers an adjacent additive tree");
      check(near(weighted_rf_distance(result.tree, truth).distance, 0.0, 1e-8),
            "NNI search recovers additive topology and lengths");
    }
  }
}

void test_nni_search_against_enumeration() {
  const auto labels = search_labels(6);
  const auto topologies = all_topologies(6);
  std::set<std::set<std::vector<std::uint64_t>>> distinct;
  for (const auto& tree : topologies) distinct.insert(split_set(tree));
  check(topologies.size() == 105 && distinct.size() == 105, "105 topologies on six taxa");

  std::mt19937_64 rng(53);
  std::size_t improved = 0;
  for (int trial = 0; trial < 3; ++trial) {
    const auto distances = random_distances(6, rng);
    std::map<std::set<std::vector<std::uint64_t>>, double> score;
    double global = std::numeric_limits<double>::infinity();
    for (auto tree : topologies) {
      const auto key = split_set(tree);
      const double value = fit_branches(tree, distances, labels).sum_squares;
      score[key] = value;
      global = std::min(global, value);
    }
    for (const auto& start : {upgma(distances, labels), topologies[static_cast<std::size_t>(trial)]}) {
      const auto result = nni_search(start, distances, labels);
      const double final_score = result.fit.sum_squares;
      check(result.local_optimum && result.fit.converged, "NNI search reaches a local optimum");
      check(near(final_score, score.at(split_set(result.tree)), 1e-9),
            "NNI search reports the fit of the returned topology");
      check(near(result.initial_sum_squares, score.at(split_set(start)), 1e-9),
            "NNI search reports the fit of the starting topology");
      check(final_score >= global - 1e-9 && final_score <= result.initial_sum_squares + 1e-9,
            "NNI search score lies between the global optimum and the start");
      for (const auto& move : nni_moves(result.tree)) {
        check(score.at(split_set(apply_nni(result.tree, move))) >= final_score - 1e-9,
              "no neighbor of the NNI result is better");
      }
      if (result.accepted_moves > 0) ++improved;
      const auto limited = nni_search(start, distances, labels, {}, 0);
      check(limited.accepted_moves == 0 &&
                near(limited.fit.sum_squares, result.initial_sum_squares, 1e-9),
            "max_moves limits the search");
    }
  }
  check(improved > 0, "NNI search improves some starting trees");
}

void test_nni_incremental_matches_exact() {
  std::mt19937_64 rng(67);
  std::normal_distribution<double> noise(0.0, 0.08);
  std::size_t incremental_cases = 0;
  std::size_t pruned_cases = 0;
  std::size_t fallback_cases = 0;
  std::size_t fully_incremental_cases = 0;
  for (const std::size_t n : {6, 9, 14}) {
    const auto labels = search_labels(n);
    for (int trial = 0; trial < 2; ++trial) {
      auto source = neighbor_joining(random_distances(n, rng), labels);
      for (auto& edge : source.edges) edge.length = 0.05 + 0.3 * std::abs(noise(rng));
      auto distances = path_distances(source);
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
          distances(i, j) = std::max(0.01, distances(i, j) * (1.0 + noise(rng)));
          if (trial == 1 && (i + 3 * j) % 7 == 0) {
            distances(i, j) = std::numeric_limits<double>::quiet_NaN();
          }
        }
      }
      const auto unrelated = neighbor_joining(random_distances(n, rng), labels);
      const auto moves = nni_moves(source);
      const auto adjacent = moves.empty() ? source : apply_nni(source, moves.front());
      for (const auto& start : {source, unrelated, adjacent}) {
        for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
          FitOptions options;
          options.objective = objective;
          const auto exact = nni_search(start, distances, labels, options);
          const auto incremental = nni_search_incremental(start, distances, labels, options);
          check(exact.local_optimum && incremental.local_optimum,
                "incremental NNI reaches a local optimum");
          check(near(exact.fit.sum_squares, incremental.fit.sum_squares,
                     1e-8 * std::max(1.0, exact.fit.sum_squares)),
                "incremental NNI matches exact final SSQ");
          check(split_set(exact.tree) == split_set(incremental.tree),
                "incremental NNI matches exact final topology");
          check(exact.accepted_moves == incremental.accepted_moves,
                "incremental NNI matches exact accepted move count");
          check(exact.evaluated_trees == incremental.evaluated_trees,
                "incremental NNI evaluates the same candidate trees");
          check(near(weighted_rf_distance(exact.tree, incremental.tree).distance, 0.0, 1e-8),
                "incremental NNI matches exact fitted lengths");
          if (incremental.incremental_scores > 0) ++incremental_cases;
          if (incremental.pruned_trees > 0) ++pruned_cases;
          if (incremental.exact_fallbacks > 0) ++fallback_cases;
          if (incremental.incremental_scores + incremental.pruned_trees +
                  incremental.exact_fallbacks ==
              incremental.evaluated_trees - 1) {
            ++fully_incremental_cases;
          }
        }
      }
    }
  }
  check(incremental_cases > 12, "incremental NNI exercises low-rank score updates");
  check(pruned_cases > 0, "incremental NNI exercises lower-bound pruning");
  check(fallback_cases > 0, "incremental NNI exercises exact fallback");
  check(fully_incremental_cases > 0,
        "incremental NNI accounts for every evaluated candidate");

  std::mt19937_64 fallback_rng(71);
  const auto labels = search_labels(10);
  const auto distances = random_distances(10, fallback_rng);
  const auto start = upgma(distances, labels);
  FitOptions unconstrained;
  unconstrained.nonnegative = false;
  const auto exact = nni_search(start, distances, labels, unconstrained);
  const auto incremental = nni_search_incremental(start, distances, labels, unconstrained);
  check(incremental.incremental_scores == 0,
        "unconstrained NNI keeps the exact LSQR path");
  check(split_set(exact.tree) == split_set(incremental.tree) &&
            near(exact.fit.sum_squares, incremental.fit.sum_squares, 1e-10),
        "unconstrained incremental wrapper matches exact search");
}

void test_spr_neighborhood() {
  std::mt19937_64 rng(73);
  for (const std::size_t n : {4, 5, 9}) {
    const auto tree = neighbor_joining(random_distances(n, rng), search_labels(n));
    const auto moves = spr_moves(tree);
    const std::size_t expected = 2 * (n - 3) * (2 * n - 7);
    check(moves.size() == expected, "binary tree has the expected distinct SPR neighbors");
    std::set<std::set<std::vector<std::uint64_t>>> distinct;
    for (const auto& move : moves) {
      const auto neighbor = apply_spr(tree, move);
      neighbor.validate();
      check(neighbor.taxon_count() == n, "SPR preserves taxon count");
      check(split_set(neighbor) != split_set(tree), "SPR excludes the original topology");
      double original_length = 0.0;
      double neighbor_length = 0.0;
      for (const auto& edge : tree.edges) original_length += edge.length;
      for (const auto& edge : neighbor.edges) neighbor_length += edge.length;
      check(near(original_length, neighbor_length, 1e-12),
            "SPR preserves total branch length");
      distinct.insert(split_set(neighbor));
    }
    check(distinct.size() == moves.size(), "SPR neighbors are distinct");

    std::set<std::set<std::vector<std::uint64_t>>> spr_topologies;
    for (const auto& move : moves) spr_topologies.insert(split_set(apply_spr(tree, move)));
    for (const auto& move : nni_moves(tree)) {
      check(spr_topologies.contains(split_set(apply_nni(tree, move))),
            "SPR neighborhood includes every NNI neighbor");
    }
  }

  Tree star;
  for (const auto& label : search_labels(5)) star.add_taxon(label);
  star.root = star.add_internal_node();
  for (int i = 0; i < 5; ++i) star.add_edge(star.root, i, 1.0);
  expect_throw([&] { (void)spr_moves(star); }, "SPR rejects a multifurcating tree");

  const auto tree = neighbor_joining(random_distances(6, rng), search_labels(6));
  expect_throw([&] { (void)apply_spr(tree, {-1, 0, false}); },
               "SPR rejects an invalid prune edge");
  expect_throw([&] { (void)apply_spr(tree, {0, 0, false}); },
               "SPR rejects identical prune and target edges");
  expect_throw([&] { (void)apply_spr(tree, {0, static_cast<int>(tree.edges.size()), false}); },
               "SPR rejects an invalid target edge");

  const auto four = four_taxon_tree({"a", "b", "c", "d"}, "ab");
  expect_throw([&] { (void)apply_spr(four, {0, 3, false}); },
               "SPR rejects a target in the transplanted component");
}

void test_spr_search_recovers_additive_tree() {
  std::mt19937_64 rng(79);
  std::uniform_real_distribution<double> length(0.05, 0.5);
  const std::size_t n = 10;
  const auto labels = search_labels(n);
  auto truth = neighbor_joining(random_distances(n, rng), labels);
  for (auto& edge : truth.edges) edge.length = length(rng);
  const auto distances = path_distances(truth);

  SprMove non_nni;
  bool found = false;
  for (const auto& move : spr_moves(truth)) {
    const auto neighbor = apply_spr(truth, move);
    if (rf_distance(truth, neighbor).distance > 2.0) {
      non_nni = move;
      found = true;
      break;
    }
  }
  check(found, "SPR test found a non-NNI neighbor");
  const auto start = apply_spr(truth, non_nni);
  for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
    FitOptions options;
    options.objective = objective;
    const auto result = spr_search(start, distances, labels, options);
    check(result.local_optimum && result.accepted_moves == 1,
          "one SPR recovers an adjacent additive tree");
    check(near(weighted_rf_distance(result.tree, truth).distance, 0.0, 1e-8),
          "SPR search recovers additive topology and lengths");
  }
}

void test_spr_search_against_enumeration() {
  const std::size_t n = 6;
  const auto labels = search_labels(n);
  const auto topologies = all_topologies(n);
  std::mt19937_64 rng(83);
  for (int trial = 0; trial < 3; ++trial) {
    const auto distances = random_distances(n, rng);
    std::map<std::set<std::vector<std::uint64_t>>, double> score;
    double global = std::numeric_limits<double>::infinity();
    for (auto tree : topologies) {
      const double value = fit_branches(tree, distances, labels).sum_squares;
      score[split_set(tree)] = value;
      global = std::min(global, value);
    }
    for (const auto& start : {upgma(distances, labels), topologies[static_cast<std::size_t>(trial)]}) {
      const auto result = spr_search(start, distances, labels);
      const double final_score = result.fit.sum_squares;
      check(result.local_optimum && result.fit.converged, "SPR search reaches a local optimum");
      check(near(final_score, score.at(split_set(result.tree)), 1e-9),
            "SPR search reports the fit of the returned topology");
      check(near(result.initial_sum_squares, score.at(split_set(start)), 1e-9),
            "SPR search reports the fit of the starting topology");
      check(final_score >= global - 1e-9 && final_score <= result.initial_sum_squares + 1e-9,
            "SPR search score lies between the global optimum and the start");
      for (const auto& move : spr_moves(result.tree)) {
        check(score.at(split_set(apply_spr(result.tree, move))) >= final_score - 1e-9,
              "no SPR neighbor of the result is better");
      }
      const auto limited = spr_search(start, distances, labels, {}, 0);
      check(limited.accepted_moves == 0 &&
                near(limited.fit.sum_squares, result.initial_sum_squares, 1e-9),
            "max_moves limits SPR search");
    }
  }
}

void test_spr_search_with_missing_distances() {
  std::mt19937_64 rng(89);
  const std::size_t n = 8;
  const auto labels = search_labels(n);
  auto distances = random_distances(n, rng);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      if ((i + 2 * j) % 5 == 0) distances(i, j) = std::numeric_limits<double>::quiet_NaN();
    }
  }
  const auto start = neighbor_joining(random_distances(n, rng), labels);
  const auto result = spr_search(start, distances, labels);
  check(result.local_optimum && result.fit.converged, "SPR handles missing distances");
  for (const auto& move : spr_moves(result.tree)) {
    auto neighbor = apply_spr(result.tree, move);
    const auto fit = fit_branches(neighbor, distances, labels);
    check(fit.sum_squares >= result.fit.sum_squares - 1e-9,
          "SPR local optimum holds with missing distances");
  }
}

void test_spr_incremental_matches_exact() {
  std::mt19937_64 rng(97);
  std::normal_distribution<double> noise(0.0, 0.08);
  std::size_t incremental_cases = 0;
  std::size_t pruned_cases = 0;
  std::size_t fallback_cases = 0;
  for (const std::size_t n : {6, 8, 10}) {
    const auto labels = search_labels(n);
    for (int trial = 0; trial < 3; ++trial) {
      auto source = neighbor_joining(random_distances(n, rng), labels);
      for (auto& edge : source.edges) edge.length = 0.05 + 0.3 * std::abs(noise(rng));
      auto distances = path_distances(source);
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
          distances(i, j) = std::max(0.01, distances(i, j) * (1.0 + noise(rng)));
          if (trial == 2 && (i + 3 * j) % 7 == 0) {
            distances(i, j) = std::numeric_limits<double>::quiet_NaN();
          }
        }
      }
      const auto unrelated = neighbor_joining(random_distances(n, rng), labels);
      const auto moves = spr_moves(source);
      const auto adjacent = moves.empty() ? source : apply_spr(source, moves.front());
      for (const auto& start : {source, unrelated, adjacent}) {
        for (const auto objective : {FitObjective::LeastSquares, FitObjective::FitchMargoliash}) {
          FitOptions options;
          options.objective = objective;
          const auto exact = spr_search(start, distances, labels, options);
          const auto incremental = spr_search_incremental(start, distances, labels, options);
          check(exact.local_optimum && incremental.local_optimum,
                "incremental SPR reaches a local optimum");
          check(near(exact.fit.sum_squares, incremental.fit.sum_squares,
                     1e-8 * std::max(1.0, exact.fit.sum_squares)),
                "incremental SPR matches exact final SSQ");
          check(split_set(exact.tree) == split_set(incremental.tree),
                "incremental SPR matches exact final topology");
          check(exact.accepted_moves == incremental.accepted_moves,
                "incremental SPR matches exact accepted move count");
          check(exact.evaluated_trees == incremental.evaluated_trees,
                "incremental SPR evaluates the same candidate trees");
          check(near(weighted_rf_distance(exact.tree, incremental.tree).distance, 0.0, 1e-8),
                "incremental SPR matches exact fitted lengths");
          if (incremental.incremental_scores > 0) ++incremental_cases;
          if (incremental.pruned_trees > 0) ++pruned_cases;
          if (incremental.exact_fallbacks > 0) ++fallback_cases;
        }
      }
    }
  }
  check(incremental_cases > 12, "incremental SPR exercises low-rank score updates");
  check(pruned_cases > 0, "incremental SPR exercises lower-bound pruning");
  check(fallback_cases > 0, "incremental SPR exercises exact fallback");

  std::mt19937_64 fallback_rng(101);
  const auto labels = search_labels(9);
  const auto distances = random_distances(9, fallback_rng);
  const auto start = upgma(distances, labels);
  FitOptions unconstrained;
  unconstrained.nonnegative = false;
  const auto exact = spr_search(start, distances, labels, unconstrained);
  const auto incremental = spr_search_incremental(start, distances, labels, unconstrained);
  check(incremental.incremental_scores == 0,
        "unconstrained SPR keeps the exact LSQR path");
  check(split_set(exact.tree) == split_set(incremental.tree) &&
            near(exact.fit.sum_squares, incremental.fit.sum_squares, 1e-10),
        "unconstrained incremental SPR wrapper matches exact search");
}

}  // namespace phylocore_test
