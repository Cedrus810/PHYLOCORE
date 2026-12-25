#pragma once

#include "phylocore/types.hpp"

#include <cstdint>
#include <random>

namespace phylocore {

SitePatternTable compress_patterns(const Alignment& alignment);

std::vector<double> bootstrap_weights(const SitePatternTable& patterns,
                                      std::mt19937_64& rng);

}  // namespace phylocore
