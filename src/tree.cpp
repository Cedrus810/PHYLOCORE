#include "phylocore/tree.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace phylocore {
namespace {

void validate_input(const DistanceMatrix& matrix, const std::vector<std::string>& labels) {
  if (labels.size() != matrix.size()) throw Error("tree label count does not match distance matrix");
  if (!matrix.finite()) throw Error("tree construction requires finite pairwise distances");
  matrix.validate();
  for (const auto& label : labels) {
    if (label.empty()) throw Error("tree labels must not be empty");
  }
}

Tree make_dynamic_nj_tree(const DistanceMatrix& matrix,
                          const std::vector<std::string>& labels) {
  validate_input(matrix, labels);
  const std::size_t n = matrix.size();
  Tree tree;
  for (const auto& label : labels) tree.add_taxon(label);
  if (n == 1) {
    tree.root = 0;
    tree.validate();
    return tree;
  }
  if (n == 2) {
    const int root = tree.add_internal_node();
    tree.add_edge(root, 0, matrix(0, 1) / 2.0);
    tree.add_edge(root, 1, matrix(0, 1) / 2.0);
    tree.root = root;
    tree.validate();
    return tree;
  }

  const std::size_t stride = 2 * n + 2;
  std::vector<double> distances(stride * stride, 0.0);
  std::vector<int> active(n);
  std::iota(active.begin(), active.end(), 0);
  std::vector<bool> active_flag(stride, false);
  std::vector<int> position(stride, -1);
  std::vector<double> row_sum(stride, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    active_flag[i] = true;
    for (std::size_t j = 0; j < n; ++j) {
      if (i == j) continue;
      distances[i * stride + j] = matrix(i, j);
      row_sum[i] += matrix(i, j);
    }
  }

  // Bin-pair heaps provide the distance-filter bound
  // Q_ij >= (m - 2) d_ij - R_i^max - R_j^max. Retired pairs are removed lazily.
  struct Candidate {
    double distance;
    int first;
    int second;
  };
  struct CandidateCompare {
    bool operator()(const Candidate& first, const Candidate& second) const {
      if (first.distance != second.distance) return first.distance > second.distance;
      if (first.first != second.first) return first.first > second.first;
      return first.second > second.second;
    }
  };
  using CandidateHeap = std::vector<Candidate>;

  const std::size_t bin_count = n >= 512 ? 32U : 16U;
  std::vector<std::vector<CandidateHeap>> heaps(
      bin_count, std::vector<CandidateHeap>(bin_count));
  std::vector<int> bin_of(stride, -1);
  std::vector<double> bin_lower(bin_count, 0.0);
  std::vector<double> bin_upper(bin_count, 0.0);
  double bin_width = 0.0;
  std::size_t rebuild_at = n / 2;
  bool use_heaps = n > 64;

  auto push_candidate = [](CandidateHeap& heap, Candidate candidate) {
    heap.push_back(candidate);
    std::push_heap(heap.begin(), heap.end(), CandidateCompare{});
  };
  auto heap_for = [&](int first, int second) -> CandidateHeap& {
    int first_bin = bin_of[first];
    int second_bin = bin_of[second];
    if (first_bin > second_bin) std::swap(first_bin, second_bin);
    return heaps[first_bin][second_bin];
  };

  auto rebuild_heaps = [&] {
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    for (const int node : active) {
      minimum = std::min(minimum, row_sum[node]);
      maximum = std::max(maximum, row_sum[node]);
    }
    bin_width = maximum > minimum ? (maximum - minimum) / bin_count : 0.0;
    for (std::size_t bin = 0; bin < bin_count; ++bin) {
      bin_lower[bin] = minimum + static_cast<double>(bin) * bin_width;
      bin_upper[bin] = minimum + static_cast<double>(bin + 1) * bin_width;
    }
    bin_upper.back() = maximum;
    for (const int node : active) {
      int bin = 0;
      if (bin_width > 0.0) {
        const double scaled = (row_sum[node] - minimum) / bin_width;
        bin = scaled >= static_cast<double>(bin_count)
                  ? static_cast<int>(bin_count - 1)
                  : static_cast<int>(std::max(0.0, scaled));
      }
      bin_of[node] = bin;
      bin_upper[bin] = std::max(bin_upper[bin], row_sum[node]);
    }
    for (auto& row : heaps) {
      for (auto& heap : row) heap.clear();
    }
    for (std::size_t i = 0; i < active.size(); ++i) {
      for (std::size_t j = i + 1; j < active.size(); ++j) {
        const int first = active[i];
        const int second = active[j];
        push_candidate(heap_for(first, second),
                       {distances[first * stride + second], first, second});
      }
    }
  };

  auto assign_bin = [&](int node) {
    int bin = 0;
    if (bin_width > 0.0) {
      const double scaled = (row_sum[node] - bin_lower.front()) / bin_width;
      bin = scaled >= static_cast<double>(bin_count)
                ? static_cast<int>(bin_count - 1)
                : static_cast<int>(std::max(0.0, scaled));
    }
    bin_of[node] = bin;
    bin_upper[bin] = std::max(bin_upper[bin], row_sum[node]);
  };

  if (use_heaps) rebuild_heaps();

  int previous_first = -1;
  int previous_second = -1;
  while (active.size() > 3) {
    const std::size_t m = active.size();
    for (std::size_t i = 0; i < active.size(); ++i) position[active[i]] = static_cast<int>(i);

    double best_q = std::numeric_limits<double>::infinity();
    int best_first = -1;
    int best_second = -1;
    std::size_t best_order = std::numeric_limits<std::size_t>::max();
    auto consider = [&](int first, int second, double q) {
      std::size_t first_position = static_cast<std::size_t>(position[first]);
      std::size_t second_position = static_cast<std::size_t>(position[second]);
      if (first_position > second_position) {
        std::swap(first_position, second_position);
        std::swap(first, second);
      }
      const std::size_t order = first_position * m + second_position;
      if (best_first < 0 || q < best_q || (q == best_q && order < best_order)) {
        best_q = q;
        best_first = first;
        best_second = second;
        best_order = order;
      }
    };
    auto score = [&](int first, int second) {
      return (static_cast<double>(m) - 2.0) *
                 distances[first * stride + second] -
             row_sum[first] - row_sum[second];
    };
    auto full_scan = [&] {
      best_q = std::numeric_limits<double>::infinity();
      best_first = -1;
      best_second = -1;
      best_order = std::numeric_limits<std::size_t>::max();
      for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = i + 1; j < m; ++j) {
          consider(active[i], active[j], score(active[i], active[j]));
        }
      }
    };

    if (!use_heaps) {
      full_scan();
    } else {
      if (previous_first >= 0 && active_flag[previous_first] &&
          active_flag[previous_second]) {
        consider(previous_first, previous_second,
                 score(previous_first, previous_second));
      }
      for (std::size_t j = 1; j < m; ++j) {
        consider(active[0], active[j], score(active[0], active[j]));
      }
      std::size_t examined = 0;
      std::vector<Candidate> examined_candidates;
      const std::size_t examination_limit = std::max<std::size_t>(64, m * m / 64);
      for (std::size_t first_bin = 0; first_bin < bin_count; ++first_bin) {
        for (std::size_t second_bin = first_bin; second_bin < bin_count;
             ++second_bin) {
          auto& heap = heaps[first_bin][second_bin];
          while (!heap.empty()) {
            while (!heap.empty() &&
                   (!active_flag[heap.front().first] ||
                    !active_flag[heap.front().second])) {
              std::pop_heap(heap.begin(), heap.end(), CandidateCompare{});
              heap.pop_back();
            }
            if (heap.empty()) break;
            const Candidate candidate = heap.front();
            const double bound = (static_cast<double>(m) - 2.0) * candidate.distance -
                                 bin_upper[first_bin] - bin_upper[second_bin];
            if (best_first >= 0) {
              const double scale = std::max(
                  {1.0, std::abs(bound), std::isfinite(best_q) ? std::abs(best_q) : 1.0});
              if (bound > best_q + 1e-10 * scale) break;
            }
            if (++examined > examination_limit) {
              // Degenerate or highly tied matrices can make pruning more expensive
              // than a dense scan. Fall back for the rest of this construction.
              use_heaps = false;
              full_scan();
              break;
            }
            std::pop_heap(heap.begin(), heap.end(), CandidateCompare{});
            heap.pop_back();
            examined_candidates.push_back(candidate);
            consider(candidate.first, candidate.second,
                     score(candidate.first, candidate.second));
          }
          if (!use_heaps) break;
        }
        if (!use_heaps) break;
      }
      if (use_heaps) {
        // Examined pairs remain candidates for later iterations.
        for (const auto& candidate : examined_candidates) {
          push_candidate(heap_for(candidate.first, candidate.second), candidate);
        }
      }
    }

    const int first = best_first;
    const int second = best_second;
    previous_first = first;
    previous_second = second;
    const int joined = tree.add_internal_node();
    const double dab = distances[first * stride + second];
    const double denominator = 2.0 * (static_cast<double>(m) - 2.0);
    const double la = 0.5 * dab + (row_sum[first] - row_sum[second]) / denominator;
    tree.add_edge(joined, first, la);
    tree.add_edge(joined, second, dab - la);

    std::vector<double> updated(stride, 0.0);
    double joined_row_sum = 0.0;
    for (const int other : active) {
      if (other == first || other == second) continue;
      const double old_first = distances[first * stride + other];
      const double old_second = distances[second * stride + other];
      updated[other] = 0.5 * (old_first + old_second - dab);
      if (updated[other] < 0.0 && updated[other] > -1e-12) updated[other] = 0.0;
      row_sum[other] = row_sum[other] - old_first - old_second + updated[other];
      joined_row_sum += updated[other];
    }
    row_sum[joined] = joined_row_sum;
    for (const int other : active) {
      if (other == first || other == second) continue;
      distances[joined * stride + other] = updated[other];
      distances[other * stride + joined] = updated[other];
    }
    distances[joined * stride + joined] = 0.0;
    active.erase(std::find(active.begin(), active.end(), second));
    active.erase(std::find(active.begin(), active.end(), first));
    active.push_back(joined);
    active_flag[first] = false;
    active_flag[second] = false;
    active_flag[joined] = true;

    if (use_heaps) {
      assign_bin(joined);
      for (const int other : active) {
        if (other == joined) continue;
        bin_upper[bin_of[other]] =
            std::max(bin_upper[bin_of[other]], row_sum[other]);
        push_candidate(heap_for(joined, other),
                       {distances[joined * stride + other], joined, other});
      }
      if (active.size() <= rebuild_at) {
        rebuild_heaps();
        rebuild_at = active.size() / 2;
      }
    }
  }

  const int first = active[0];
  const int second = active[1];
  const int third = active[2];
  const double d12 = distances[first * stride + second];
  const double d13 = distances[first * stride + third];
  const double d23 = distances[second * stride + third];
  const int root = tree.add_internal_node();
  tree.add_edge(root, first, 0.5 * (d12 + d13 - d23));
  tree.add_edge(root, second, 0.5 * (d12 + d23 - d13));
  tree.add_edge(root, third, 0.5 * (d13 + d23 - d12));
  tree.root = root;
  tree.validate();
  return tree;
}

Tree make_tree(const DistanceMatrix& matrix,
               const std::vector<std::string>& labels,
               BuildMethod method) {
  validate_input(matrix, labels);
  const std::size_t n = matrix.size();
  Tree tree;
  for (const auto& label : labels) tree.add_taxon(label);
  if (n == 1) {
    tree.root = 0;
    tree.validate();
    return tree;
  }
  if (n == 2) {
    const int root = tree.add_internal_node();
    tree.add_edge(root, 0, matrix(0, 1) / 2.0);
    tree.add_edge(root, 1, matrix(0, 1) / 2.0);
    tree.root = root;
    tree.validate();
    return tree;
  }

  const std::size_t stride = 2 * n + 2;
  std::vector<double> distances(stride * stride, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) distances[i * stride + j] = matrix(i, j);
  }
  std::vector<int> active(n);
  std::iota(active.begin(), active.end(), 0);
  std::vector<double> heights(stride, 0.0);
  std::vector<std::size_t> cluster_sizes(stride, 1);
  std::vector<double> row_sum(stride, 0.0);
  std::vector<double> variances;
  if (method == BuildMethod::Bionj) {
    variances.assign(stride * stride, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
        variances[i * stride + j] = matrix(i, j);
      }
    }
  }
  if (method != BuildMethod::Upgma) {
    for (const int i : active) {
      for (const int j : active) {
        if (i != j) row_sum[i] += distances[i * stride + j];
      }
    }
  }

  while (active.size() > (method == BuildMethod::Upgma ? 2U : 3U)) {
    const std::size_t m = active.size();
    std::size_t best_i = 0;
    std::size_t best_j = 1;
    double best_score = std::numeric_limits<double>::infinity();
    auto better_score = [&](double score) {
      if (!std::isfinite(best_score)) return true;
      if (method != BuildMethod::Bionj) return score < best_score;
      const double scale = std::max({1.0, std::abs(score), std::abs(best_score)});
      return score < best_score - 1e-12 * scale;
    };
    for (std::size_t i = 0; i < m; ++i) {
      for (std::size_t j = i + 1; j < m; ++j) {
        const double dij = distances[active[i] * stride + active[j]];
        const double score = method != BuildMethod::Upgma
            ? (static_cast<double>(m) - 2.0) * dij - row_sum[active[i]] - row_sum[active[j]]
            : dij;
        if (better_score(score)) {
          best_score = score;
          best_i = i;
          best_j = j;
        }
      }
    }
    const int a = active[best_i];
    const int b = active[best_j];
    const int joined = tree.add_internal_node();
    cluster_sizes[joined] = cluster_sizes[a] + cluster_sizes[b];
    const double dab = distances[a * stride + b];
    double lambda = 0.5;
    double la = 0.0;
    double lb = 0.0;
    if (method != BuildMethod::Upgma) {
      const double denominator = 2.0 * (static_cast<double>(m) - 2.0);
      la = 0.5 * dab + (row_sum[a] - row_sum[b]) / denominator;
      if (method == BuildMethod::Bionj) {
        const double vab = variances[a * stride + b];
        if (vab != 0.0) {
          double variance_difference = 0.0;
          for (const int c : active) {
            if (c == a || c == b) continue;
            variance_difference += variances[b * stride + c] - variances[a * stride + c];
          }
          lambda = 0.5 + variance_difference / (denominator * vab);
          lambda = std::clamp(lambda, 0.0, 1.0);
        }
      }
      lb = dab - la;
      tree.add_edge(joined, a, la);
      tree.add_edge(joined, b, lb);
    } else {
      const double height = dab / 2.0;
      tree.add_edge(joined, a, height - heights[a]);
      tree.add_edge(joined, b, height - heights[b]);
      heights[joined] = height;
    }

    std::vector<double> updated(stride, 0.0);
    std::vector<double> updated_variance(stride, 0.0);
    double joined_row_sum = 0.0;
    for (std::size_t k = 0; k < m; ++k) {
      if (k == best_i || k == best_j) continue;
      const int c = active[k];
      const double old_ac = distances[a * stride + c];
      const double old_bc = distances[b * stride + c];
      if (method == BuildMethod::Bionj) {
        updated[c] = lambda * (old_ac - la) + (1.0 - lambda) * (old_bc - lb);
        updated_variance[c] =
            lambda * variances[a * stride + c] +
            (1.0 - lambda) * variances[b * stride + c] -
            lambda * (1.0 - lambda) * variances[a * stride + b];
      } else if (method == BuildMethod::Nj) {
        updated[c] = 0.5 * (old_ac + old_bc - dab);
      } else {
        updated[c] = (cluster_sizes[a] * old_ac + cluster_sizes[b] * old_bc) /
                     static_cast<double>(cluster_sizes[a] + cluster_sizes[b]);
      }
      if (updated[c] < 0.0 && updated[c] > -1e-12) updated[c] = 0.0;
      if (method != BuildMethod::Upgma) {
        row_sum[c] = row_sum[c] - old_ac - old_bc + updated[c];
        joined_row_sum += updated[c];
      }
    }
    if (method != BuildMethod::Upgma) row_sum[joined] = joined_row_sum;
    for (std::size_t k = 0; k < m; ++k) {
      if (k == best_i || k == best_j) continue;
      const int c = active[k];
      distances[joined * stride + c] = updated[c];
      distances[c * stride + joined] = updated[c];
      if (method == BuildMethod::Bionj) {
        variances[joined * stride + c] = updated_variance[c];
        variances[c * stride + joined] = updated_variance[c];
      }
    }
    distances[joined * stride + joined] = 0.0;
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(best_j));
    active.erase(active.begin() + static_cast<std::ptrdiff_t>(best_i));
    active.push_back(joined);
  }

  const int a = active[0];
  const int b = active[1];
  const int root = tree.add_internal_node();
  if (method != BuildMethod::Upgma) {
    const int c = active[2];
    const double dab = distances[a * stride + b];
    const double dac = distances[a * stride + c];
    const double dbc = distances[b * stride + c];
    tree.add_edge(root, a, 0.5 * (dab + dac - dbc));
    tree.add_edge(root, b, 0.5 * (dab + dbc - dac));
    tree.add_edge(root, c, 0.5 * (dac + dbc - dab));
  } else {
    const double dab = distances[a * stride + b];
    const double height = dab / 2.0;
    tree.add_edge(root, a, height - heights[a]);
    tree.add_edge(root, b, height - heights[b]);
  }
  tree.root = root;
  tree.validate();
  return tree;
}

}  // namespace

Tree neighbor_joining(const DistanceMatrix& matrix, const std::vector<std::string>& labels) {
  return make_tree(matrix, labels, BuildMethod::Nj);
}

Tree dynamic_neighbor_joining(const DistanceMatrix& matrix,
                              const std::vector<std::string>& labels) {
  return make_dynamic_nj_tree(matrix, labels);
}

Tree bionj(const DistanceMatrix& matrix, const std::vector<std::string>& labels) {
  return make_tree(matrix, labels, BuildMethod::Bionj);
}

Tree upgma(const DistanceMatrix& matrix, const std::vector<std::string>& labels) {
  return make_tree(matrix, labels, BuildMethod::Upgma);
}

Tree build_tree(const DistanceMatrix& matrix,
                const std::vector<std::string>& labels,
                BuildMethod method) {
  if (method == BuildMethod::DynamicNj) return dynamic_neighbor_joining(matrix, labels);
  return make_tree(matrix, labels, method);
}

}  // namespace phylocore
