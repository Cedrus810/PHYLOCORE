#include "phylocore/types.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>

namespace phylocore {

TaxonTable TaxonTable::from_labels(std::vector<std::string> labels) {
  TaxonTable table;
  for (auto& label : labels) table.add(std::move(label));
  return table;
}

std::size_t TaxonTable::add(std::string label) {
  if (label.empty()) throw Error("taxon labels must not be empty");
  if (index_.contains(label)) throw Error("duplicate taxon label: " + label);
  const auto id = labels_.size();
  index_.emplace(label, id);
  labels_.push_back(std::move(label));
  return id;
}

std::optional<std::size_t> TaxonTable::find(const std::string& label) const {
  const auto it = index_.find(label);
  if (it == index_.end()) return std::nullopt;
  return it->second;
}

const std::string& TaxonTable::label(std::size_t id) const {
  return labels_.at(id);
}

void TaxonTable::validate() const {
  if (labels_.size() != index_.size()) throw Error("invalid taxon table");
}

std::size_t Alignment::length() const {
  if (sequences.empty()) return 0;
  return sequences.front().size();
}

char Alignment::normalize(char state) const {
  if (state >= 'a' && state <= 'z') state = static_cast<char>(state - 'a' + 'A');
  if (alphabet != "protein" && state == 'U') state = 'T';
  return state;
}

void Alignment::validate() const {
  taxa.validate();
  if (alphabet != "dna" && alphabet != "rna" && alphabet != "protein") {
    throw Error("unsupported alphabet: " + alphabet);
  }
  if (sequences.size() != taxa.size()) {
    throw Error("sequence count does not match taxon count");
  }
  const auto sites = length();
  for (const auto& sequence : sequences) {
    if (sequence.size() != sites) throw Error("alignment sequences have unequal lengths");
  }
  if (!site_weights.empty() && site_weights.size() != sites) {
    throw Error("site weight count does not match alignment length");
  }
  for (const auto weight : site_weights) {
    if (!std::isfinite(weight) || weight < 0.0) throw Error("invalid site weight");
  }
  if (!partitions.empty() && partitions.size() != sites) {
    throw Error("partition count does not match alignment length");
  }
  if (sites > 0 && site_weights.empty()) {
    // Immutable views are not exposed; callers normally materialize defaults.
    throw Error("alignment site weights are not initialized");
  }
  const std::string dna = "ACGTURYSWKMBDHVN-.?";
  const std::string protein = "ARNDCQEGHILKMFPSTWYVXBZJUO*-.?";
  for (const auto& sequence : sequences) {
    for (char state : sequence) {
      const char normalized = normalize(state);
      const auto& allowed = alphabet == "protein" ? protein : dna;
      if (allowed.find(normalized) == std::string::npos) {
        throw Error(std::string("invalid ") + alphabet + " state: " + state);
      }
    }
  }
}

void SitePatternTable::validate() const {
  if (alphabet != "dna" && alphabet != "rna" && alphabet != "protein") {
    throw Error("unsupported pattern alphabet: " + alphabet);
  }
  if (patterns.size() != weights.size() || patterns.size() != partitions.size()) {
    throw Error("pattern table arrays have inconsistent sizes");
  }
  for (std::size_t i = 0; i < patterns.size(); ++i) {
    if (patterns[i].size() != taxon_count) throw Error("pattern width does not match taxa");
    if (!std::isfinite(weights[i]) || weights[i] < 0.0) throw Error("invalid pattern weight");
  }
}

DistanceMatrix::DistanceMatrix(std::size_t n, double fill) : n_(n), lower_(n * (n + 1) / 2, fill) {}

double& DistanceMatrix::operator()(std::size_t i, std::size_t j) {
  return lower_.at(index(i, j));
}

double DistanceMatrix::operator()(std::size_t i, std::size_t j) const {
  return lower_.at(index(i, j));
}

bool DistanceMatrix::finite() const {
  return std::all_of(lower_.begin(), lower_.end(), [](double value) {
    return std::isfinite(value);
  });
}

void DistanceMatrix::validate() const {
  for (std::size_t i = 0; i < n_; ++i) {
    if ((*this)(i, i) != 0.0) throw Error("distance diagonal must be zero");
    for (std::size_t j = i + 1; j < n_; ++j) {
      if ((*this)(i, j) < 0.0) throw Error("negative distance");
    }
  }
}

int Tree::add_taxon(std::string label) {
  if (root != -1) throw Error("cannot add taxa after tree construction starts");
  for (const auto& existing : taxon_labels) {
    if (existing && *existing == label) throw Error("duplicate taxon label in tree: " + label);
  }
  const int node = static_cast<int>(adjacency.size());
  const int taxon = static_cast<int>(taxon_labels.size());
  taxon_labels.emplace_back(std::move(label));
  taxon_nodes.push_back(node);
  node_to_taxon.push_back(taxon);
  adjacency.emplace_back();
  return node;
}

int Tree::add_internal_node() {
  const int id = static_cast<int>(adjacency.size());
  adjacency.emplace_back();
  node_to_taxon.push_back(-1);
  return id;
}

void Tree::add_edge(int u, int v, double length) {
  if (u < 0 || v < 0 || u == v) {
    throw Error("invalid tree edge: " + std::to_string(u) + " -- " + std::to_string(v));
  }
  if (static_cast<std::size_t>(u) >= adjacency.size() ||
      static_cast<std::size_t>(v) >= adjacency.size()) {
    throw Error("tree edge references an unknown node");
  }
  if (!std::isfinite(length)) throw Error("non-finite branch length");
  const int edge_id = static_cast<int>(edges.size());
  edges.push_back({u, v, length});
  adjacency[u].emplace_back(v, edge_id);
  adjacency[v].emplace_back(u, edge_id);
}

bool Tree::is_taxon(int node) const {
  return node >= 0 && static_cast<std::size_t>(node) < node_to_taxon.size() &&
         node_to_taxon[node] >= 0;
}

void Tree::validate() const {
  if (taxon_labels.empty()) throw Error("tree has no taxa");
  if (taxon_nodes.size() != taxon_labels.size() ||
      node_to_taxon.size() != adjacency.size()) {
    throw Error("tree taxon/node mappings are inconsistent");
  }
  for (std::size_t taxon = 0; taxon < taxon_nodes.size(); ++taxon) {
    const int node = taxon_nodes[taxon];
    if (node < 0 || static_cast<std::size_t>(node) >= node_to_taxon.size() ||
        node_to_taxon[node] != static_cast<int>(taxon) || !taxon_labels[taxon]) {
      throw Error("tree taxon/node mappings are inconsistent");
    }
  }
  if (root < 0 || static_cast<std::size_t>(root) >= adjacency.size()) {
    throw Error("tree has no valid root");
  }
  if (edges.size() + 1 != adjacency.size()) {
    throw Error("tree is not a single acyclic graph");
  }
  std::vector<bool> seen(adjacency.size(), false);
  std::vector<int> stack{root};
  while (!stack.empty()) {
    const int node = stack.back();
    stack.pop_back();
    if (seen.at(node)) throw Error("tree contains a cycle");
    seen[node] = true;
    for (const auto& [next, edge] : adjacency[node]) {
      (void)edge;
      if (!seen[next]) stack.push_back(next);
    }
  }
  if (std::find(seen.begin(), seen.end(), false) != seen.end()) {
    throw Error("tree is disconnected");
  }
}

}  // namespace phylocore
