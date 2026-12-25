#include "phylocore/distance.hpp"

#include "protein_distance.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace phylocore {
namespace {

std::string canonical_model(std::string model) {
  std::transform(model.begin(), model.end(), model.begin(), [](unsigned char ch) {
    return static_cast<char>(std::tolower(ch));
  });
  if (model == "p" || model == "p-distance" || model == "hamming") return "p";
  if (model == "jc" || model == "jc69" || model == "jukes-cantor") return "jc69";
  if (model == "k80" || model == "kimura" || model == "kimura-2-parameter") return "k80";
  if (model == "phylip-k80" || model == "phylip-kimura") return "phylip-k80";
  if (model == "f84") return "f84";
  if (model == "tn93") return "tn93";
  if (model == "logdet") return "logdet";
  if (model == "jtt") return "jtt";
  if (model == "pam" || model == "dayhoff" || model == "dcmut") return "pam";
  throw Error("unsupported distance model: " + model);
}

bool valid_dna(char state) {
  return state == 'A' || state == 'C' || state == 'G' || state == 'T';
}

bool transition(char a, char b) {
  return (a == 'A' && b == 'G') || (a == 'G' && b == 'A') ||
         (a == 'C' && b == 'T') || (a == 'T' && b == 'C');
}

int base_index(char state) {
  switch (state) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
  }
}

// Applies `distance` to the 4x4 table of weighted state pairs of every taxon pair.
template <typename Function>
DistanceMatrix map_pair_counts(const SitePatternTable& patterns,
                               const std::vector<double>& weights,
                               const std::string& model,
                               Function&& distance) {
  DistanceMatrix matrix(patterns.taxon_count);
  matrix.model = model;
  for (std::size_t i = 0; i < patterns.taxon_count; ++i) {
    for (std::size_t j = i + 1; j < patterns.taxon_count; ++j) {
      std::array<double, 16> counts{};
      for (std::size_t p = 0; p < patterns.patterns.size(); ++p) {
        const double weight = weights.empty() ? patterns.weights[p] : weights[p];
        if (weight == 0.0) continue;
        const int a = base_index(patterns.patterns[p][i]);
        const int b = base_index(patterns.patterns[p][j]);
        if (a < 0 || b < 0) continue;
        counts[static_cast<std::size_t>(a * 4 + b)] += weight;
      }
      matrix(i, j) = distance(counts);
    }
  }
  return matrix;
}

struct F84Parameters {
  std::array<double, 4> frequency{};
  double xi = 0.0;
  double xv = 0.0;
  double fracchange = 0.0;
};

std::array<double, 4> estimate_base_frequencies(const SitePatternTable& patterns,
                                                const std::vector<double>& weights,
                                                const std::string& model_name) {
  std::array<double, 4> counts{};
  double total = 0.0;
  for (std::size_t p = 0; p < patterns.patterns.size(); ++p) {
    const double weight = weights.empty() ? patterns.weights[p] : weights[p];
    if (weight == 0.0) continue;
    for (char state : patterns.patterns[p]) {
      const int base = base_index(state);
      if (base < 0) continue;
      counts[base] += weight;
      total += weight;
    }
  }
  if (!(total > 0.0)) {
    throw UndefinedDistanceError(model_name + " requires at least one unambiguous nucleotide");
  }
  for (auto& count : counts) count /= total;
  for (const double frequency : counts) {
    if (!(frequency > 0.0)) {
      throw UndefinedDistanceError(
          model_name + " requires positive empirical frequencies for A, C, G, and T");
    }
  }
  return counts;
}

F84Parameters estimate_f84_parameters(const SitePatternTable& patterns,
                                      const std::vector<double>& weights) {
  const auto counts = estimate_base_frequencies(patterns, weights, "F84");

  const double freq_r = counts[0] + counts[2];
  const double freq_y = counts[1] + counts[3];
  const double freq_gr = counts[2] / freq_r;
  const double freq_ty = counts[3] / freq_y;
  constexpr double ttratio = 2.0;
  const double aa = ttratio * freq_r * freq_y - counts[0] * counts[2] - counts[1] * counts[3];
  const double bb = counts[0] * freq_gr + counts[1] * freq_ty;
  F84Parameters result;
  result.frequency = counts;
  // A negative value means that these frequencies cannot support the requested
  // ti/tv ratio; like PHYLIP, fall back to the smallest ratio they allow.
  result.xi = std::max(0.0, aa / (aa + bb));
  result.xv = 1.0 - result.xi;
  result.fracchange = result.xi * (2.0 * counts[0] * freq_gr + 2.0 * counts[1] * freq_ty) +
                      result.xv * (1.0 - counts[0] * counts[0] - counts[1] * counts[1] -
                                   counts[2] * counts[2] - counts[3] * counts[3]);
  return result;
}

double f84_distance(const std::array<double, 16>& counts,
                    const std::array<double, 4>& frequency,
                    double xv,
                    double fracchange) {
  double valid = 0.0;
  double differences = 0.0;
  for (std::size_t a = 0; a < 4; ++a) {
    for (std::size_t b = 0; b < 4; ++b) {
      valid += counts[a * 4 + b];
      if (a != b) differences += counts[a * 4 + b];
    }
  }
  if (valid == 0.0) return std::numeric_limits<double>::quiet_NaN();
  if (differences == 0.0) return 0.0;

  const double freq_r = frequency[0] + frequency[2];
  const double freq_y = frequency[1] + frequency[3];
  const double freq_ar = frequency[0] / freq_r;
  const double freq_cy = frequency[1] / freq_y;
  const double freq_gr = frequency[2] / freq_r;
  const double freq_ty = frequency[3] / freq_y;

  struct Term {
    double weight;
    double aa;
    double bb;
    double cc;
  };
  std::vector<Term> terms;
  terms.reserve(16);
  for (std::size_t a = 0; a < 4; ++a) {
    for (std::size_t b = 0; b < 4; ++b) {
      const double weight = counts[a * 4 + b];
      if (weight == 0.0) continue;
      const double aa = a == b ? frequency[a] : 0.0;
      double bb = 0.0;
      if ((a == 0 || a == 2) && (b == 0 || b == 2)) {
        bb = frequency[a] * (b == 0 ? freq_ar : freq_gr);
      } else if ((a == 1 || a == 3) && (b == 1 || b == 3)) {
        bb = frequency[a] * (b == 1 ? freq_cy : freq_ty);
      }
      const double cc = frequency[a] * frequency[b];
      terms.push_back({weight, aa, bb, cc});
    }
  }

  auto score = [&](double tt) {
    const double z1zz = std::exp(-tt);
    const double z1 = std::exp(-xv * tt);
    const double y1 = 1.0 - z1;
    const double z1yy = z1 - z1zz;
    const double z1xv = z1 * xv;
    double result = 0.0;
    for (const auto& term : terms) {
      const double denominator = term.aa * z1zz + term.bb * z1yy + term.cc * y1;
      if (!(denominator > 0.0)) return std::numeric_limits<double>::quiet_NaN();
      result += term.weight * (z1zz * (term.bb - term.aa) + z1xv * (term.cc - term.bb)) /
                denominator;
    }
    return result;
  };

  double lower = 1e-12;
  double upper = 0.1;
  double lower_score = score(lower);
  if (!std::isfinite(lower_score) || lower_score <= 0.0) {
    return std::numeric_limits<double>::infinity();
  }
  double upper_score = score(upper);
  while (upper_score > 0.0 && upper < 1e6) {
    upper *= 2.0;
    upper_score = score(upper);
  }
  if (!std::isfinite(upper_score) || upper_score > 0.0) {
    return std::numeric_limits<double>::infinity();
  }
  for (int iteration = 0; iteration < 100; ++iteration) {
    const double middle = 0.5 * (lower + upper);
    const double middle_score = score(middle);
    if (middle_score > 0.0) lower = middle;
    else upper = middle;
  }
  return fracchange * 0.5 * (lower + upper);
}

DistanceMatrix compute_f84(const SitePatternTable& patterns,
                           const std::vector<double>& weights) {
  const auto parameters = estimate_f84_parameters(patterns, weights);
  return map_pair_counts(patterns, weights, "f84", [&](const std::array<double, 16>& counts) {
    return f84_distance(counts, parameters.frequency, parameters.xv, parameters.fracchange);
  });
}

using Matrix4 = std::array<double, 16>;

struct LogDetDecomposition {
  bool ok = false;
  int sign = 0;
  double log_absolute_determinant = 0.0;
};

LogDetDecomposition logdet4(Matrix4 matrix) {
  LogDetDecomposition result;
  result.sign = 1;
  for (std::size_t column = 0; column < 4; ++column) {
    std::size_t pivot_row = column;
    for (std::size_t row = column + 1; row < 4; ++row) {
      if (std::abs(matrix[row * 4 + column]) >
          std::abs(matrix[pivot_row * 4 + column])) {
        pivot_row = row;
      }
    }
    const double pivot = matrix[pivot_row * 4 + column];
    if (pivot == 0.0 || !std::isfinite(pivot)) return result;
    if (pivot_row != column) {
      for (std::size_t j = 0; j < 4; ++j) {
        std::swap(matrix[column * 4 + j], matrix[pivot_row * 4 + j]);
      }
      result.sign = -result.sign;
    }
    const double diagonal = matrix[column * 4 + column];
    result.sign *= diagonal < 0.0 ? -1 : 1;
    result.log_absolute_determinant += std::log(std::abs(diagonal));
    for (std::size_t row = column + 1; row < 4; ++row) {
      const double factor = matrix[row * 4 + column] / diagonal;
      for (std::size_t j = column + 1; j < 4; ++j) {
        matrix[row * 4 + j] -= factor * matrix[column * 4 + j];
      }
    }
  }
  result.ok = std::isfinite(result.log_absolute_determinant);
  return result;
}

double logdet_distance(const std::array<double, 16>& counts) {
  double valid = 0.0;
  std::array<double, 4> row_sum{};
  std::array<double, 4> column_sum{};
  for (std::size_t a = 0; a < 4; ++a) {
    for (std::size_t b = 0; b < 4; ++b) {
      const double count = counts[a * 4 + b];
      valid += count;
      row_sum[a] += count;
      column_sum[b] += count;
    }
  }
  if (valid == 0.0) return std::numeric_limits<double>::quiet_NaN();
  for (std::size_t base = 0; base < 4; ++base) {
    if (!(row_sum[base] > 0.0) || !(column_sum[base] > 0.0)) {
      return std::numeric_limits<double>::infinity();
    }
  }

  Matrix4 matrix{};
  for (std::size_t i = 0; i < 16; ++i) matrix[i] = counts[i];
  const auto decomposition = logdet4(matrix);
  if (!decomposition.ok || decomposition.sign <= 0) {
    return std::numeric_limits<double>::infinity();
  }
  double frequency_log_product = 0.0;
  for (std::size_t base = 0; base < 4; ++base) {
    frequency_log_product += std::log(row_sum[base]) + std::log(column_sum[base]);
  }
  const double distance = -0.25 *
      (decomposition.log_absolute_determinant - 0.5 * frequency_log_product);
  if (!std::isfinite(distance)) return std::numeric_limits<double>::infinity();
  if (distance < 0.0 && distance > -1e-12) return 0.0;
  if (distance < 0.0) return std::numeric_limits<double>::quiet_NaN();
  return distance;
}

DistanceMatrix compute_logdet(const SitePatternTable& patterns,
                              const std::vector<double>& weights) {
  return map_pair_counts(patterns, weights, "logdet", logdet_distance);
}

double matrix_max_abs(const Matrix4& matrix) {
  double result = 0.0;
  for (const double value : matrix) result = std::max(result, std::abs(value));
  return result;
}

double matrix_infinity_norm(const Matrix4& matrix) {
  double result = 0.0;
  for (std::size_t row = 0; row < 4; ++row) {
    double sum = 0.0;
    for (std::size_t column = 0; column < 4; ++column) {
      sum += std::abs(matrix[row * 4 + column]);
    }
    result = std::max(result, sum);
  }
  return result;
}

Matrix4 matrix_multiply(const Matrix4& first, const Matrix4& second) {
  Matrix4 result{};
  for (std::size_t row = 0; row < 4; ++row) {
    for (std::size_t column = 0; column < 4; ++column) {
      double value = 0.0;
      for (std::size_t k = 0; k < 4; ++k) {
        value += first[row * 4 + k] * second[k * 4 + column];
      }
      result[row * 4 + column] = value;
    }
  }
  return result;
}

Matrix4 matrix_exponential_4(const Matrix4& matrix) {
  Matrix4 identity{};
  for (std::size_t i = 0; i < 4; ++i) identity[i * 4 + i] = 1.0;
  double norm = matrix_infinity_norm(matrix);
  if (norm == 0.0) return identity;

  int squarings = 0;
  while (norm > 0.5) {
    norm *= 0.5;
    ++squarings;
  }
  const double scale = std::ldexp(1.0, -squarings);
  Matrix4 scaled = matrix;
  for (auto& value : scaled) value *= scale;

  Matrix4 result = identity;
  Matrix4 term = identity;
  for (int order = 1; order <= 24; ++order) {
    term = matrix_multiply(term, scaled);
    for (auto& value : term) value /= static_cast<double>(order);
    for (std::size_t i = 0; i < result.size(); ++i) result[i] += term[i];
    if (matrix_max_abs(term) < 1e-17) break;
  }
  for (int i = 0; i < squarings; ++i) result = matrix_multiply(result, result);
  return result;
}

Matrix4 tn93_probabilities(const std::array<double, 4>& frequency,
                            double kappa1,
                            double kappa2,
                            double distance) {
  Matrix4 rates{};
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = 0; j < 4; ++j) {
      if (i != j) rates[i * 4 + j] = 1.0;
    }
  }
  rates[0 * 4 + 2] = rates[2 * 4 + 0] = kappa1;
  rates[1 * 4 + 3] = rates[3 * 4 + 1] = kappa2;

  Matrix4 q{};
  double mean_rate = 0.0;
  for (std::size_t i = 0; i < 4; ++i) {
    double row_sum = 0.0;
    for (std::size_t j = 0; j < 4; ++j) {
      if (i == j) continue;
      q[i * 4 + j] = frequency[j] * rates[i * 4 + j];
      row_sum += q[i * 4 + j];
    }
    q[i * 4 + i] = -row_sum;
    mean_rate -= frequency[i] * q[i * 4 + i];
  }
  if (!(mean_rate > 0.0)) throw Error("TN93 produced an invalid mean substitution rate");

  Matrix4 generator = q;
  for (auto& value : generator) value *= distance / mean_rate;
  return matrix_exponential_4(generator);
}

struct NelderMeadPoint {
  std::array<double, 3> x{};
  double value = std::numeric_limits<double>::infinity();
};

NelderMeadPoint nelder_mead(const std::function<double(const std::array<double, 3>&)>& objective,
                            std::array<double, 3> initial,
                            double step,
                            int max_iterations) {
  std::vector<NelderMeadPoint> simplex(4);
  simplex[0] = {initial, objective(initial)};
  for (std::size_t axis = 0; axis < 3; ++axis) {
    auto point = initial;
    point[axis] += step;
    simplex[axis + 1] = {point, objective(point)};
  }
  auto sort_simplex = [&]() {
    std::sort(simplex.begin(), simplex.end(), [](const auto& a, const auto& b) {
      return a.value < b.value;
    });
  };
  sort_simplex();
  for (int iteration = 0; iteration < max_iterations; ++iteration) {
    sort_simplex();
    double spread = 0.0;
    for (const auto& point : simplex) {
      for (std::size_t axis = 0; axis < 3; ++axis) {
        spread = std::max(spread, std::abs(point.x[axis] - simplex.front().x[axis]));
      }
    }
    if (spread < 1e-8 && simplex.back().value - simplex.front().value < 1e-8) break;
    std::array<double, 3> centroid{};
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t axis = 0; axis < 3; ++axis) centroid[axis] += simplex[i].x[axis] / 3.0;
    }
    auto reflected = centroid;
    for (std::size_t axis = 0; axis < 3; ++axis) {
      reflected[axis] = centroid[axis] + (centroid[axis] - simplex.back().x[axis]);
    }
    const double reflected_value = objective(reflected);
    if (reflected_value < simplex.front().value) {
      auto expanded = centroid;
      for (std::size_t axis = 0; axis < 3; ++axis) {
        expanded[axis] = centroid[axis] + 2.0 * (reflected[axis] - centroid[axis]);
      }
      const double expanded_value = objective(expanded);
      simplex.back() = expanded_value < reflected_value ? NelderMeadPoint{expanded, expanded_value}
                                                        : NelderMeadPoint{reflected, reflected_value};
      continue;
    }
    if (reflected_value < simplex[2].value) {
      simplex.back() = {reflected, reflected_value};
      continue;
    }
    const bool outside = reflected_value < simplex.back().value;
    auto contracted = centroid;
    for (std::size_t axis = 0; axis < 3; ++axis) {
      const double target = outside ? reflected[axis] : simplex.back().x[axis];
      contracted[axis] = centroid[axis] + 0.5 * (target - centroid[axis]);
    }
    const double contracted_value = objective(contracted);
    if (contracted_value < (outside ? reflected_value : simplex.back().value)) {
      simplex.back() = {contracted, contracted_value};
      continue;
    }
    for (std::size_t i = 1; i < simplex.size(); ++i) {
      for (std::size_t axis = 0; axis < 3; ++axis) {
        simplex[i].x[axis] = simplex.front().x[axis] +
                            0.5 * (simplex[i].x[axis] - simplex.front().x[axis]);
      }
      simplex[i].value = objective(simplex[i].x);
    }
  }
  sort_simplex();
  return simplex.front();
}

double tn93_distance(const std::array<double, 16>& counts,
                     const std::array<double, 4>& frequency) {
  double valid = 0.0;
  double differences = 0.0;
  for (std::size_t a = 0; a < 4; ++a) {
    for (std::size_t b = 0; b < 4; ++b) {
      valid += counts[a * 4 + b];
      if (a != b) differences += counts[a * 4 + b];
    }
  }
  if (valid == 0.0) return std::numeric_limits<double>::quiet_NaN();
  if (differences == 0.0) return 0.0;

  constexpr double min_log_kappa = -13.815510557964274;
  constexpr double max_log_kappa = 13.815510557964274;
  constexpr double min_log_distance = -27.631021115928547;
  constexpr double max_log_distance = std::log(1000.0);
  auto objective = [&](const std::array<double, 3>& parameters) {
    for (const double value : parameters) {
      if (!std::isfinite(value)) return std::numeric_limits<double>::infinity();
    }
    if (parameters[0] < min_log_kappa || parameters[0] > max_log_kappa ||
        parameters[1] < min_log_kappa || parameters[1] > max_log_kappa ||
        parameters[2] < min_log_distance || parameters[2] > max_log_distance) {
      return std::numeric_limits<double>::infinity();
    }
    const double kappa1 = std::exp(parameters[0]);
    const double kappa2 = std::exp(parameters[1]);
    const double distance = std::exp(parameters[2]);
    const auto probability = tn93_probabilities(frequency, kappa1, kappa2, distance);
    double negative_log_likelihood = 0.0;
    for (std::size_t a = 0; a < 4; ++a) {
      for (std::size_t b = 0; b < 4; ++b) {
        const double count = counts[a * 4 + b];
        if (count == 0.0) continue;
        const double value = probability[a * 4 + b];
        if (!(value > 0.0) || !std::isfinite(value)) {
          return std::numeric_limits<double>::infinity();
        }
        negative_log_likelihood -= count * std::log(value);
      }
    }
    return negative_log_likelihood;
  };

  const double p_distance = differences / valid;
  const double initial_distance = std::max(1e-6, p_distance);
  const std::vector<std::array<double, 3>> starts{
      {std::log(2.0), std::log(2.0), std::log(initial_distance)},
      {0.0, 0.0, std::log(initial_distance)},
      {std::log(5.0), std::log(5.0), std::log(initial_distance)},
  };
  NelderMeadPoint best;
  for (const auto& start : starts) {
    auto candidate = nelder_mead(objective, start, 0.5, 400);
    candidate = nelder_mead(objective, candidate.x, 0.1, 200);
    if (candidate.value < best.value) best = candidate;
  }
  if (!std::isfinite(best.value)) return std::numeric_limits<double>::infinity();
  const double distance = std::exp(best.x[2]);
  if (distance >= 999.999) return std::numeric_limits<double>::infinity();
  return distance;
}

DistanceMatrix compute_tn93(const SitePatternTable& patterns,
                            const std::vector<double>& weights) {
  const auto frequency = estimate_base_frequencies(patterns, weights, "TN93");
  return map_pair_counts(patterns, weights, "tn93", [&](const std::array<double, 16>& counts) {
    return tn93_distance(counts, frequency);
  });
}

double phylip_k80(double p, double transitions, double transversions) {
  const double observed_same = 1.0 - p;
  if (transitions == 0.0 && transversions == 0.0) return 0.0;
  if (!(observed_same > 0.0)) return std::numeric_limits<double>::infinity();

  // PHYLIP 3.697 defaults: equal base frequencies and ti/tv = 2.
  constexpr double xv = 0.4;
  constexpr double fracchange = 0.6;
  auto score = [&](double tt) {
    const double p1 = std::exp(-tt);
    const double p2 = std::exp(-xv * tt) - p1;
    const double p3 = 1.0 - std::exp(-xv * tt);
    const double q1 = p1 + p2 / 2.0 + p3 / 4.0;
    const double q2 = p2 / 2.0 + p3 / 4.0;
    const double q3 = p3 / 2.0;
    return 0.5 * p1 * (transitions / q2 - observed_same / q1) +
           0.25 * xv * std::exp(-xv * tt) *
               (2.0 * transversions / q3 - transitions / q2 - observed_same / q1);
  };

  double lower = 1e-12;
  double upper = 0.1;
  double lower_score = score(lower);
  if (!std::isfinite(lower_score) || lower_score <= 0.0) {
    return std::numeric_limits<double>::infinity();
  }
  double upper_score = score(upper);
  while (upper_score > 0.0 && upper < 1e6) {
    upper *= 2.0;
    upper_score = score(upper);
  }
  if (upper_score > 0.0 || !std::isfinite(upper_score)) {
    return std::numeric_limits<double>::infinity();
  }
  for (int iteration = 0; iteration < 100; ++iteration) {
    const double middle = 0.5 * (lower + upper);
    const double middle_score = score(middle);
    if (middle_score > 0.0) lower = middle;
    else upper = middle;
  }
  return fracchange * 0.5 * (lower + upper);
}

double transform(const std::string& model, double p, double transitions, double transversions) {
  if (model == "p") return p;
  if (model == "phylip-k80") return phylip_k80(p, transitions, transversions);
  if (model == "jc69") {
    const double argument = 1.0 - 4.0 * p / 3.0;
    if (argument <= 0.0) return std::numeric_limits<double>::infinity();
    return -0.75 * std::log(argument);
  }
  const double q = transversions;
  const double argument_p = 1.0 - 2.0 * transitions - q;
  const double argument_q = 1.0 - 2.0 * q;
  if (argument_p <= 0.0 || argument_q <= 0.0) {
    return std::numeric_limits<double>::infinity();
  }
  return -0.5 * std::log(argument_p) - 0.25 * std::log(argument_q);
}

}  // namespace

DistanceMatrix compute_distance(const Alignment& alignment, const std::string& model) {
  return compute_distance(compress_patterns(alignment), model);
}

namespace {

constexpr std::size_t packed_patterns_per_word = 32;

struct PackedDnaPatterns {
  std::size_t words = 0;
  std::vector<std::vector<std::uint64_t>> codes;
  std::vector<std::vector<std::uint64_t>> valid;
  std::vector<double> group_weights;
  std::vector<std::vector<std::uint64_t>> group_masks;
};

std::optional<PackedDnaPatterns> make_packed_dna_patterns(
    const SitePatternTable& patterns, const std::vector<double>& weights) {
  if (patterns.taxon_count < 2 || patterns.patterns.size() < 64) return std::nullopt;
  std::map<double, std::size_t> group_index;
  std::vector<double> group_weights;
  for (std::size_t p = 0; p < patterns.patterns.size(); ++p) {
    const double weight = weights.empty() ? patterns.weights[p] : weights[p];
    if (!std::isfinite(weight) || weight < 0.0 || std::floor(weight) != weight) {
      return std::nullopt;
    }
    if (weight == 0.0) continue;
    const auto [it, inserted] = group_index.emplace(weight, group_weights.size());
    if (inserted) group_weights.push_back(weight);
    if (group_weights.size() > 16) return std::nullopt;
  }

  PackedDnaPatterns packed;
  packed.words = (patterns.patterns.size() + packed_patterns_per_word - 1) /
                 packed_patterns_per_word;
  packed.codes.assign(patterns.taxon_count, std::vector<std::uint64_t>(packed.words, 0));
  packed.valid.assign(patterns.taxon_count, std::vector<std::uint64_t>(packed.words, 0));
  packed.group_weights = std::move(group_weights);
  packed.group_masks.assign(packed.group_weights.size(),
                            std::vector<std::uint64_t>(packed.words, 0));
  for (std::size_t p = 0; p < patterns.patterns.size(); ++p) {
    const double weight = weights.empty() ? patterns.weights[p] : weights[p];
    if (weight != 0.0) {
      const auto group = group_index.at(weight);
      packed.group_masks[group][p / packed_patterns_per_word] |=
          std::uint64_t{1} << (2 * (p % packed_patterns_per_word));
    }
    for (std::size_t taxon = 0; taxon < patterns.taxon_count; ++taxon) {
      const int base = base_index(patterns.patterns[p][taxon]);
      if (base < 0) continue;
      packed.valid[taxon][p / packed_patterns_per_word] |=
          std::uint64_t{1} << (2 * (p % packed_patterns_per_word));
      packed.codes[taxon][p / packed_patterns_per_word] |=
          static_cast<std::uint64_t>(base)
          << (2 * (p % packed_patterns_per_word));
    }
  }
  return packed;
}

DistanceMatrix compute_packed_dna_distance(const SitePatternTable& patterns,
                                           const std::string& model,
                                           const PackedDnaPatterns& packed) {
  DistanceMatrix matrix(patterns.taxon_count);
  matrix.model = model;
  constexpr std::uint64_t low_bits = 0x5555555555555555ULL;
  for (std::size_t i = 0; i < patterns.taxon_count; ++i) {
    for (std::size_t j = i + 1; j < patterns.taxon_count; ++j) {
      double valid = 0.0;
      double mismatches = 0.0;
      double transitions = 0.0;
      for (std::size_t group = 0; group < packed.group_weights.size(); ++group) {
        const double weight = packed.group_weights[group];
        for (std::size_t word = 0; word < packed.words; ++word) {
          const auto valid_bits = packed.valid[i][word] & packed.valid[j][word] &
                                  packed.group_masks[group][word];
          if (valid_bits == 0) continue;
          const auto xor_bits = packed.codes[i][word] ^ packed.codes[j][word];
          const auto mismatch_bits = (xor_bits | (xor_bits >> 1)) & low_bits & valid_bits;
          const auto transition_bits =
              mismatch_bits & ((xor_bits >> 1) & low_bits) & ~(xor_bits & low_bits);
          valid += weight * static_cast<double>(std::popcount(valid_bits));
          mismatches += weight * static_cast<double>(std::popcount(mismatch_bits));
          transitions += weight * static_cast<double>(std::popcount(transition_bits));
        }
      }
      if (valid == 0.0) {
        matrix(i, j) = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      const double p = mismatches / valid;
      const double ti = transitions / valid;
      const double tv = (mismatches - transitions) / valid;
      matrix(i, j) = transform(model, p, ti, tv);
    }
  }
  return matrix;
}

}  // namespace

DistanceMatrix compute_distance(const SitePatternTable& patterns,
                                const std::string& requested_model,
                                const std::vector<double>& weights) {
  patterns.validate();
  const std::string model = canonical_model(requested_model);
  if (!weights.empty() && weights.size() != patterns.patterns.size()) {
    throw Error("bootstrap weight count does not match pattern count");
  }
  if (model == "jtt" || model == "pam") return compute_protein_distance(patterns, model, weights);
  if (patterns.alphabet == "protein") {
    throw Error("DNA distance models require a DNA/RNA alignment");
  }
  if (model == "f84") return compute_f84(patterns, weights);
  if (model == "tn93") return compute_tn93(patterns, weights);
  if (model == "logdet") return compute_logdet(patterns, weights);
  if (model == "p" || model == "jc69" || model == "k80" || model == "phylip-k80") {
    if (const auto packed = make_packed_dna_patterns(patterns, weights)) {
      return compute_packed_dna_distance(patterns, model, *packed);
    }
  }
  DistanceMatrix matrix(patterns.taxon_count);
  matrix.model = model;
  for (std::size_t i = 0; i < patterns.taxon_count; ++i) {
    for (std::size_t j = i + 1; j < patterns.taxon_count; ++j) {
      double valid = 0.0;
      double mismatches = 0.0;
      double transitions = 0.0;
      double transversions = 0.0;
      for (std::size_t p = 0; p < patterns.patterns.size(); ++p) {
        const double weight = weights.empty() ? patterns.weights[p] : weights[p];
        if (weight == 0.0) continue;
        const char a = patterns.patterns[p][i];
        const char b = patterns.patterns[p][j];
        if (!valid_dna(a) || !valid_dna(b)) continue;
        valid += weight;
        if (a != b) {
          mismatches += weight;
          if (transition(a, b)) transitions += weight;
          else transversions += weight;
        }
      }
      if (valid == 0.0) {
        matrix(i, j) = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      const double p = mismatches / valid;
      const double ti = transitions / valid;
      const double tv = transversions / valid;
      matrix(i, j) = transform(model, p, ti, tv);
    }
  }
  return matrix;
}

}  // namespace phylocore
