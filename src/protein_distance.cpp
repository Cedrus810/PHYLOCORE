#include "protein_distance.hpp"

#include "protein_models.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace phylocore {
namespace {

constexpr double kMinimumDistance = 1e-5;
constexpr int kIterations = 20;
constexpr double kMaximumDistance = 10000.0;
constexpr char kAminoAcids[] = "ARNDCQEGHILKMFPSTWYV";

struct StateSet {
  std::array<int, 2> state{};
  int count = 0;
};

StateSet protein_states(char state) {
  state = static_cast<char>(std::toupper(static_cast<unsigned char>(state)));
  const std::string amino_acids(kAminoAcids);
  const auto found = amino_acids.find(state);
  if (found != std::string::npos) return {{static_cast<int>(found), 0}, 1};
  if (state == 'B') return {{2, 3}, 2};  // N/D
  if (state == 'Z') return {{5, 6}, 2};  // Q/E
  if (state == 'X' || state == '-' || state == '?' || state == '*' || state == '.') return {};
  if (state == 'J' || state == 'O' || state == 'U') {
    throw Error(std::string("unsupported protein state for JTT/PAM distance: ") + state);
  }
  throw Error(std::string("invalid protein state: ") + state);
}

struct LikelihoodTerm {
  double weight = 0.0;
  std::array<double, protein_models::state_count> coefficient{};
};

std::vector<LikelihoodTerm> make_terms(const std::map<std::pair<char, char>, double>& observed,
                                       const protein_models::Model& model) {
  std::vector<LikelihoodTerm> terms;
  terms.reserve(observed.size());
  for (const auto& [pair, weight] : observed) {
    const auto first = protein_states(pair.first);
    const auto second = protein_states(pair.second);
    LikelihoodTerm term;
    term.weight = weight;
    for (std::size_t m = 0; m < protein_models::state_count; ++m) {
      double coefficient = 0.0;
      for (int a = 0; a < first.count; ++a) {
        for (int b = 0; b < second.count; ++b) {
          coefficient += model.eigenvector[m][first.state[a]] *
                         model.eigenvector[m][second.state[b]];
        }
      }
      term.coefficient[m] = coefficient;
    }
    terms.push_back(term);
  }
  return terms;
}

double protein_distance(const std::map<std::pair<char, char>, double>& observed,
                        const protein_models::Model& model) {
  const auto terms = make_terms(observed, model);
  double tt = 0.1;
  double delta = tt / 2.0;
  bool infinite = false;
  for (int iteration = 0; iteration < kIterations; ++iteration) {
    double slope = 0.0;
    double curvature = 0.0;
    bool negative_infinity = false;
    for (const auto& term : terms) {
      double p = 0.0;
      double dp = 0.0;
      double d2p = 0.0;
      for (std::size_t m = 0; m < protein_models::state_count; ++m) {
        const double eigenvalue = model.eigenvalue[m];
        const double q = term.coefficient[m] * std::exp(eigenvalue * tt);
        p += q;
        dp += eigenvalue * q;
        d2p += eigenvalue * eigenvalue * q;
      }
      if (!(p > 0.0) || !std::isfinite(p)) {
        negative_infinity = true;
        continue;
      }
      const double ratio = dp / p;
      slope += term.weight * ratio;
      curvature += term.weight * (d2p / p - ratio * ratio);
    }
    if (negative_infinity) {
      delta /= -2.0;
      tt += delta;
    } else if (curvature < 0.0) {
      tt -= slope / curvature;
      if (tt > kMaximumDistance) {
        infinite = true;
        break;
      }
    } else {
      if ((slope > 0.0 && delta < 0.0) || (slope < 0.0 && delta > 0.0)) delta /= -2.0;
      tt += delta;
    }
    if (tt < kMinimumDistance && !infinite) tt = kMinimumDistance;
  }
  if (infinite || !std::isfinite(tt)) return std::numeric_limits<double>::infinity();
  return std::max(kMinimumDistance, tt);
}

}  // namespace

DistanceMatrix compute_protein_distance(const SitePatternTable& patterns,
                                        const std::string& model_name,
                                        const std::vector<double>& weights) {
  patterns.validate();
  if (patterns.alphabet != "protein") {
    throw Error("JTT/PAM distances require a protein alignment");
  }
  if (!weights.empty() && weights.size() != patterns.patterns.size()) {
    throw Error("bootstrap weight count does not match pattern count");
  }
  const protein_models::Model* model = nullptr;
  std::string canonical;
  if (model_name == "jtt") {
    model = &protein_models::jtt();
    canonical = "jtt";
  } else if (model_name == "pam" || model_name == "dayhoff" || model_name == "dcmut") {
    model = &protein_models::pam();
    canonical = "pam";
  } else {
    throw Error("unsupported protein distance model: " + model_name);
  }

  DistanceMatrix matrix(patterns.taxon_count);
  matrix.model = canonical;
  matrix.missing_policy = "pairwise";
  for (std::size_t i = 0; i < patterns.taxon_count; ++i) {
    for (std::size_t j = i + 1; j < patterns.taxon_count; ++j) {
      std::map<std::pair<char, char>, double> observed;
      double valid = 0.0;
      for (std::size_t p = 0; p < patterns.patterns.size(); ++p) {
        const double weight = weights.empty() ? patterns.weights[p] : weights[p];
        if (weight == 0.0) continue;
        const char first = static_cast<char>(std::toupper(static_cast<unsigned char>(patterns.patterns[p][i])));
        const char second = static_cast<char>(std::toupper(static_cast<unsigned char>(patterns.patterns[p][j])));
        if (protein_states(first).count == 0 || protein_states(second).count == 0) continue;
        valid += weight;
        observed[{first, second}] += weight;
      }
      matrix(i, j) = valid == 0.0 ? std::numeric_limits<double>::quiet_NaN()
                                  : protein_distance(observed, *model);
    }
  }
  return matrix;
}

}  // namespace phylocore
