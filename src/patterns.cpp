#include "phylocore/patterns.hpp"

#include <numeric>
#include <unordered_map>

namespace phylocore {

SitePatternTable compress_patterns(const Alignment& alignment) {
  alignment.validate();
  SitePatternTable result;
  result.taxon_count = alignment.taxa.size();
  result.alphabet = alignment.alphabet;
  result.site_to_pattern.reserve(alignment.length());
  std::unordered_map<std::string, std::size_t> index;
  for (std::size_t site = 0; site < alignment.length(); ++site) {
    std::string pattern;
    pattern.reserve(alignment.taxa.size());
    for (const auto& sequence : alignment.sequences) {
      pattern.push_back(alignment.normalize(sequence[site]));
    }
    const std::string partition = alignment.partitions.empty() ? std::string{} : alignment.partitions[site];
    std::string key = partition;
    key.push_back('\0');
    key += pattern;
    const auto [it, inserted] = index.emplace(std::move(key), result.patterns.size());
    if (inserted) {
      result.patterns.push_back(std::move(pattern));
      result.partitions.push_back(partition);
      result.weights.push_back(0.0);
    }
    const auto id = it->second;
    result.weights[id] += alignment.site_weights.empty() ? 1.0 : alignment.site_weights[site];
    result.site_to_pattern.push_back(id);
  }
  result.validate();
  return result;
}

std::vector<double> bootstrap_weights(const SitePatternTable& patterns,
                                      std::mt19937_64& rng) {
  patterns.validate();
  std::vector<double> weights(patterns.patterns.size(), 0.0);
  if (patterns.patterns.empty()) return weights;
  const double total = std::accumulate(patterns.weights.begin(), patterns.weights.end(), 0.0);
  if (!(total > 0.0)) throw Error("cannot bootstrap an alignment with zero total weight");
  std::discrete_distribution<std::size_t> draw(patterns.weights.begin(), patterns.weights.end());
  const auto replicates = static_cast<std::uint64_t>(std::llround(total));
  for (std::uint64_t i = 0; i < replicates; ++i) ++weights[draw(rng)];
  return weights;
}

}  // namespace phylocore
