#pragma once

#include <array>

namespace phylocore::protein_models {

inline constexpr std::size_t state_count = 20;
using Vector20 = std::array<double, state_count>;
using Matrix20 = std::array<Vector20, state_count>;

struct Model {
  Vector20 eigenvalue{};
  Matrix20 eigenvector{};  // eigenvector[m][a] follows PHYLIP's prob[m][a]
};

const Model& jtt();
const Model& pam();

}  // namespace phylocore::protein_models
