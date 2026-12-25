#pragma once

#include "phylocore/types.hpp"

#include <filesystem>
#include <string>

namespace phylocore {

Alignment read_alignment(const std::filesystem::path& path,
                         const std::string& alphabet = "dna");
void write_alignment(const Alignment& alignment, const std::filesystem::path& path);

std::pair<DistanceMatrix, std::vector<std::string>> read_labeled_distance_matrix(
    const std::filesystem::path& path);
DistanceMatrix read_distance_matrix(const std::filesystem::path& path);
void write_distance_matrix(const DistanceMatrix& matrix,
                           const std::vector<std::string>& labels,
                           const std::filesystem::path& path);

Tree read_newick(const std::filesystem::path& path);
std::vector<Tree> read_newick_ensemble(const std::filesystem::path& path);
void write_newick(const Tree& tree, const std::filesystem::path& path);
std::string to_newick(const Tree& tree);

}  // namespace phylocore
