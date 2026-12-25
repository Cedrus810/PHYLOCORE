#pragma once

#include "phylocore/types.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace phylocore {

using SplitMask = std::vector<std::uint64_t>;

inline std::size_t popcount(const SplitMask& mask) {
  std::size_t count = 0;
  for (const auto word : mask) count += static_cast<std::size_t>(std::popcount(word));
  return count;
}

inline bool contains(const SplitMask& mask, std::size_t bit) {
  return (mask[bit / 64] >> (bit % 64)) & 1U;
}

inline SplitMask complement(const SplitMask& mask, std::size_t taxon_count) {
  auto result = mask;
  for (std::size_t i = 0; i < taxon_count; ++i) {
    result[i / 64] ^= std::uint64_t{1} << (i % 64);
  }
  return result;
}

// The smaller side of the bipartition; ties take the lexicographically smaller mask.
inline SplitMask canonical_split(SplitMask mask, std::size_t taxon_count) {
  auto other = complement(mask, taxon_count);
  const auto left = popcount(mask);
  const auto right = popcount(other);
  if (left > right || (left == right && other < mask)) return other;
  return mask;
}

// Terminal branch length of every taxon, by local taxon ID. Edges joined by an
// unlabeled degree-2 node (such as a bifurcating root) form a single branch.
std::vector<double> terminal_branch_lengths(const Tree& tree);

}  // namespace phylocore
