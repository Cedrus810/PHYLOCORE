#include <phylocore/phylocore.hpp>

#include <iostream>

int main() {
  phylocore::Alignment alignment;
  alignment.taxa = phylocore::TaxonTable::from_labels({"a", "b", "c", "d"});
  alignment.sequences = {
      "ACGTACGTACGTACGTACGT",
      "ACGTACGTACGTACGTACGA",
      "ACGTACGTACGTACGTTCGT",
      "ACGTTCGTACGTACGTTCGA",
  };
  alignment.site_weights.assign(alignment.length(), 1.0);
  alignment.partitions.assign(alignment.length(), {});
  alignment.validate();

  const auto distances = phylocore::compute_distance(alignment, "k80");
  if (!distances.finite()) return 1;
  const auto tree = phylocore::build_tree(
      distances, alignment.taxa.labels(), phylocore::BuildMethod::Nj);
  std::cout << phylocore::to_newick(tree);
  return 0;
}
