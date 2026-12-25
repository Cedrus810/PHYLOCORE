#pragma once

#include "phylocore/types.hpp"

namespace phylocore {

enum class BuildMethod { Nj, Bionj, Upgma, DynamicNj };

Tree neighbor_joining(const DistanceMatrix& matrix, const std::vector<std::string>& labels);
Tree dynamic_neighbor_joining(const DistanceMatrix& matrix,
                              const std::vector<std::string>& labels);
Tree bionj(const DistanceMatrix& matrix, const std::vector<std::string>& labels);
Tree upgma(const DistanceMatrix& matrix, const std::vector<std::string>& labels);
Tree build_tree(const DistanceMatrix& matrix,
                const std::vector<std::string>& labels,
                BuildMethod method);

}  // namespace phylocore
