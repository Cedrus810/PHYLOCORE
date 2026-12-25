#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace phylocore {

class Error : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

// The data do not define a distance under the requested model, for example because
// a base needed for the empirical frequencies is absent.
class UndefinedDistanceError : public Error {
 public:
  using Error::Error;
};

class TaxonTable {
 public:
  static TaxonTable from_labels(std::vector<std::string> labels);

  std::size_t add(std::string label);
  std::optional<std::size_t> find(const std::string& label) const;
  const std::string& label(std::size_t id) const;
  const std::vector<std::string>& labels() const { return labels_; }
  std::size_t size() const { return labels_.size(); }
  void validate() const;

 private:
  std::vector<std::string> labels_;
  std::unordered_map<std::string, std::size_t> index_;
};

struct Alignment {
  TaxonTable taxa;
  std::string alphabet = "dna";
  std::vector<std::string> sequences;
  std::vector<double> site_weights;
  std::vector<std::string> partitions;

  std::size_t length() const;
  void validate() const;
  char normalize(char state) const;
};

struct SitePatternTable {
  std::size_t taxon_count = 0;
  std::string alphabet = "dna";
  std::vector<std::string> patterns;
  std::vector<double> weights;
  std::vector<std::string> partitions;
  std::vector<std::size_t> site_to_pattern;

  void validate() const;
};

class DistanceMatrix {
 public:
  DistanceMatrix() = default;
  explicit DistanceMatrix(std::size_t n, double fill = 0.0);

  std::size_t size() const { return n_; }
  double& operator()(std::size_t i, std::size_t j);
  double operator()(std::size_t i, std::size_t j) const;
  bool finite() const;
  void validate() const;

  std::string model;
  std::string missing_policy = "pairwise";

 private:
  std::size_t n_ = 0;
  std::vector<double> lower_;

  static std::size_t index(std::size_t i, std::size_t j) {
    if (i < j) std::swap(i, j);
    return i * (i + 1) / 2 + j;
  }
};

struct TreeEdge {
  int u = -1;
  int v = -1;
  double length = 0.0;
};

struct Tree {
  std::vector<std::optional<std::string>> taxon_labels;
  std::vector<int> taxon_nodes;
  std::vector<int> node_to_taxon;
  std::vector<TreeEdge> edges;
  std::vector<std::vector<std::pair<int, int>>> adjacency;
  int root = -1;

  int add_taxon(std::string label);
  int add_internal_node();
  void add_edge(int u, int v, double length = 0.0);
  std::size_t taxon_count() const { return taxon_labels.size(); }
  int taxon_node(std::size_t taxon) const { return taxon_nodes.at(taxon); }
  int taxon_id(int node) const { return node_to_taxon.at(node); }
  bool is_taxon(int node) const;
  void validate() const;
};

struct Split {
  std::vector<std::uint64_t> mask;
  double support = 0.0;
  double mean_length = 0.0;
};

struct ConsensusOptions {
  enum class Method { Majority, Strict } method = Method::Majority;
};

struct BootstrapOptions {
  std::size_t replicates = 100;
  std::uint64_t seed = 42;
};

}  // namespace phylocore
