#include "test_framework.hpp"
#include "tests.hpp"

#include <array>
#include <random>

namespace phylocore_test {

void test_public_api() {
  check(phylocore::kVersionMajor >= 0 && phylocore::kVersionMinor >= 0 &&
            phylocore::kVersionPatch >= 0,
        "public version components are non-negative");
  const std::string expected = std::to_string(phylocore::kVersionMajor) + "." +
                               std::to_string(phylocore::kVersionMinor) + "." +
                               std::to_string(phylocore::kVersionPatch);
  check(phylocore::kVersion == expected, "public version string is consistent");
}

void test_taxon_table() {
  auto taxa = TaxonTable::from_labels({"a", "long-taxon-label"});
  check(taxa.size() == 2, "taxon table size");
  check(taxa.find("long-taxon-label") == 1, "taxon lookup");
  check(!taxa.find("missing"), "missing taxon lookup");
  expect_throw([&] { taxa.add("a"); }, "duplicate taxon");
  expect_throw([&] { taxa.add(""); }, "empty taxon");
}

}  // namespace phylocore_test
