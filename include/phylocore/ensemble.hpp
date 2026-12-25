#pragma once

#include "phylocore/types.hpp"

#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace phylocore {

std::vector<Split> extract_splits(const Tree& tree);

class TreeEnsembleAccumulator {
 public:
  void add(const Tree& tree, double weight = 1.0);

  std::size_t tree_count() const { return tree_count_; }
  std::size_t taxon_count() const { return taxon_count_; }
  double total_weight() const { return total_weight_; }

  std::vector<Split> split_support() const;
  Tree consensus(ConsensusOptions options = {}) const;

 private:
  bool initialized_ = false;
  std::size_t taxon_count_ = 0;
  std::vector<std::string> labels_;
  std::map<std::string, std::size_t> label_index_;
  std::map<std::vector<std::uint64_t>, std::pair<double, double>> counts_;
  std::vector<double> terminal_sum_;
  double total_weight_ = 0.0;
  std::size_t tree_count_ = 0;
};

Tree consensus_tree(const std::vector<Tree>& trees,
                    const std::vector<double>& weights = {},
                    ConsensusOptions options = {});

}  // namespace phylocore
