#pragma once

#include "phylocore/types.hpp"

namespace phylocore {

DistanceMatrix compute_protein_distance(const SitePatternTable& patterns,
                                        const std::string& model,
                                        const std::vector<double>& weights);

}  // namespace phylocore
