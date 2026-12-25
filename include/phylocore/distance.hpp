#pragma once

#include "phylocore/patterns.hpp"

namespace phylocore {

DistanceMatrix compute_distance(const Alignment& alignment, const std::string& model);
DistanceMatrix compute_distance(const SitePatternTable& patterns,
                                const std::string& model,
                                const std::vector<double>& weights = {});

}  // namespace phylocore
