#pragma once

#include "phylocore/phylocore.hpp"
#include "sha256.hpp"

#include <cstddef>
#include <cstdint>
#include <random>
#include <string>
#include <string_view>
#include <vector>

namespace phylocore_bench {

inline phylocore::Alignment make_synthetic_alignment(std::size_t taxon_count,
                                                     std::size_t length,
                                                     std::string alphabet,
                                                     double mutation_rate,
                                                     double missing_rate,
                                                     std::uint64_t seed) {
  if (taxon_count == 0 || length == 0) {
    throw phylocore::Error("synthetic alignment dimensions must be positive");
  }
  if (mutation_rate < 0.0 || mutation_rate > 1.0 || missing_rate < 0.0 ||
      missing_rate > 1.0) {
    throw phylocore::Error("synthetic rates must be in [0, 1]");
  }

  const std::string states = alphabet == "protein"
      ? "ARNDCQEGHILKMFPSTWYV"
      : "ACGT";
  if (alphabet != "dna" && alphabet != "rna" && alphabet != "protein") {
    throw phylocore::Error("unsupported synthetic alphabet: " + alphabet);
  }

  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::uniform_int_distribution<std::size_t> state_index(0, states.size() - 1);

  std::string ancestor;
  ancestor.reserve(length);
  for (std::size_t site = 0; site < length; ++site) {
    ancestor.push_back(states[state_index(rng)]);
  }

  phylocore::Alignment alignment;
  alignment.alphabet = std::move(alphabet);
  std::vector<std::string> labels;
  labels.reserve(taxon_count);
  for (std::size_t taxon = 0; taxon < taxon_count; ++taxon) {
    labels.push_back("taxon" + std::to_string(taxon));
  }
  alignment.taxa = phylocore::TaxonTable::from_labels(std::move(labels));
  alignment.sequences.reserve(taxon_count);
  for (std::size_t taxon = 0; taxon < taxon_count; ++taxon) {
    std::string sequence;
    sequence.reserve(length);
    for (std::size_t site = 0; site < length; ++site) {
      if (unit(rng) < missing_rate) {
        sequence.push_back(alignment.alphabet == "protein" ? 'X' : 'N');
      } else if (unit(rng) < mutation_rate) {
        sequence.push_back(states[state_index(rng)]);
      } else {
        sequence.push_back(ancestor[site]);
      }
    }
    alignment.sequences.push_back(std::move(sequence));
  }
  alignment.site_weights.assign(length, 1.0);
  alignment.partitions.assign(length, {});
  alignment.validate();
  return alignment;
}

inline std::string alignment_to_fasta(const phylocore::Alignment& alignment) {
  std::string output;
  for (std::size_t i = 0; i < alignment.taxa.size(); ++i) {
    output += '>';
    output += alignment.taxa.label(i);
    output += '\n';
    output += alignment.sequences[i];
    output += '\n';
  }
  return output;
}

inline std::string alignment_hash(const phylocore::Alignment& alignment) {
  return Sha256::hash(alignment_to_fasta(alignment));
}

}  // namespace phylocore_bench
