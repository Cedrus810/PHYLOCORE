#include "test_framework.hpp"
#include "tests.hpp"

#include <array>
#include <random>

namespace phylocore_test {

void test_io_and_patterns() {
  TempDir temp;
  const auto fasta = temp.path / "aligned.fasta";
  std::ofstream(fasta) << ">a\nACGTACGT\n>b desc\nACGTACGA\n>c\nACGTTCGT\n";
  const auto alignment = read_alignment(fasta);
  check(alignment.taxa.size() == 3, "FASTA taxon count");
  check(alignment.length() == 8, "FASTA alignment length");
  check(alignment.sequences[1] == "ACGTACGA", "FASTA sequence parsing");

  const auto phylip = temp.path / "aligned.phy";
  std::ofstream(phylip) << "3 8\na         ACGTACGT\nb         ACGTACGA\nc         ACGTTCGT\n";
  const auto phylip_alignment = read_alignment(phylip);
  check(phylip_alignment.sequences == alignment.sequences, "PHYLIP and FASTA agree");

  const auto patterns = compress_patterns(alignment);
  check(patterns.patterns.size() == 6, "pattern compression count");
  check(patterns.site_to_pattern.size() == alignment.length(), "site-to-pattern mapping");
  const double total = std::accumulate(patterns.weights.begin(), patterns.weights.end(), 0.0);
  check(near(total, 8.0), "pattern weights preserve site count");

  auto partitioned = alignment;
  partitioned.partitions = {"x", "x", "x", "x", "y", "y", "y", "y"};
  const auto partitioned_patterns = compress_patterns(partitioned);
  check(partitioned_patterns.patterns.size() > patterns.patterns.size(),
        "partitions prevent pattern merging");

  const auto newick = temp.path / "tree.nwk";
  write_newick(four_taxon_tree({"a", "b", "c", "d"}, "ab"), newick);
  const auto roundtrip = read_newick(newick);
  check(roundtrip.taxon_count() == 4, "Newick round-trip taxon count");
  check(extract_splits(roundtrip).size() == 1, "Newick round-trip splits");

  const auto duplicate_distances = temp.path / "duplicate-distances.txt";
  std::ofstream(duplicate_distances)
      << "3\n"
      << "a 0 1 2\n"
      << "a 1 0 3\n"
      << "b 2 3 0\n";
  expect_throw([&] { (void)read_labeled_distance_matrix(duplicate_distances); },
               "duplicate distance matrix label");
}

void test_phylip_wrapped_layouts() {
  TempDir temp;
  const std::vector<std::string> expected{"ACGTAACCGGTT", "AAGTATCCGCTT", "CCGTGACAGGTA"};
  const auto read = [&](const std::string& name, const std::string& text) {
    const auto path = temp.path / name;
    std::ofstream(path) << text;
    return read_alignment(path).sequences;
  };
  const auto parses_to_expected = [&](const std::string& name, const std::string& text) {
    try {
      return read(name, text) == expected;
    } catch (const std::exception&) {
      return false;
    }
  };

  check(parses_to_expected("interleaved.phy",
             "3 12\n"
             "a         ACGT\nb         AAGT\nc         CCGT\n\n"
             "          AACC\n          ATCC\n          GACA\n\n"
             "          GGTT\n          GCTT\n          GGTA\n"),
        "interleaved PHYLIP with three equal blocks");
  check(parses_to_expected("interleaved-short.phy",
             "3 12\n"
             "a         ACGTA\nb         AAGTA\nc         CCGTG\n\n"
             "          ACCGG\n          TCCGC\n          ACAGG\n\n"
             "          TT\n          TT\n          TA\n"),
        "interleaved PHYLIP with a short final block");
  check(parses_to_expected("interleaved-flush.phy",
             "3 12\n"
             "a         ACGT\nb         AAGT\nc         CCGT\n\n"
             "AACC\nATCC\nGACA\n\n"
             "GG TT\nGC TT\nGG TA\n"),
        "interleaved PHYLIP without indentation in later blocks");
  check(parses_to_expected("interleaved-labels.phy",
             "3 12\n"
             "a         ACGTAA\nb         AAGTAT\nc         CCGTGA\n\n"
             "a         CCGGTT\nb         CCGCTT\nc         CAGGTA\n"),
        "interleaved PHYLIP with repeated labels");
  check(parses_to_expected("interleaved-strict-labels.phy",
             "3 12\n"
             "LABEL_AAAAACGTAA\nLABEL_BBBBAAGTAT\nLABEL_CCCCCCGTGA\n\n"
             "LABEL_AAAACCGGTT\nLABEL_BBBBCCGCTT\nLABEL_CCCCCAGGTA\n"),
        "interleaved PHYLIP with repeated ten-character labels");
  try {
    read("no-sequence.phy", "2 4\nabc\nxyz       ACGT\n");
    check(false, "record without a sequence is rejected");
  } catch (const Error&) {
    // A phylocore::Error, not a bare std::out_of_range.
  }
  check(parses_to_expected("sequential.phy",
             "3 12\n"
             "a         ACGT\n          AACC\n          GGTT\n"
             "b         AAGT\n          ATCC\n          GCTT\n"
             "c         CCGT\n          GACA\n          GGTA\n"),
        "sequential PHYLIP wrapped over three lines");
  check(parses_to_expected("sequential-mixed.phy",
             "3 12\n"
             "a         ACGTAACCGGTT\n"
             "b         AAGTAT\n          CCGCTT\n"
             "c         CCGT\n          GACA\n          GGTA\n"),
        "sequential PHYLIP with unevenly wrapped records");
  expect_throw([&] {
    read("too-long.phy", "2 4\na         AC\nb         AC\n          GT\n          GT\n          GT\n");
  }, "PHYLIP continuation beyond the declared length");
}

void test_distance_matrix_symmetry() {
  TempDir temp;
  const auto path = temp.path / "asymmetric.txt";
  std::ofstream(path) << "3\na 0 1 2\nb 9 0 3\nc 2 3 0\n";
  expect_throw([&] { (void)read_labeled_distance_matrix(path); },
               "asymmetric distance matrix");

  const auto missing = temp.path / "missing.txt";
  std::ofstream(missing) << "3\na 0 nan 2\nb NaN 0 +3\nc 2 3 0\n";
  try {
    const auto matrix = read_distance_matrix(missing);
    check(std::isnan(matrix(0, 1)) && matrix(1, 2) == 3.0, "nan entries are read as missing");
  } catch (const std::exception&) {
    check(false, "distance matrix with nan entries is readable");
  }
  const auto half = temp.path / "half-missing.txt";
  std::ofstream(half) << "2\na 0 nan\nb 1 0\n";
  expect_throw([&] { (void)read_distance_matrix(half); }, "distance missing on one side only");
  const auto text = temp.path / "text.txt";
  std::ofstream(text) << "2\na 0 1x\nb 1x 0\n";
  expect_throw([&] { (void)read_distance_matrix(text); }, "malformed distance value");

  for (const std::string size : {"-3", "18446744073709551615", "3000000000"}) {
    std::ofstream(text) << size << "\na 0 1 2\nb 1 0 3\nc 2 3 0\n";
    try {
      (void)read_distance_matrix(text);
      check(false, "impossible distance matrix size " + size);
    } catch (const Error&) {
    } catch (const std::exception&) {
      check(false, "distance matrix size " + size + " raises phylocore::Error");
    }
    std::ofstream(text) << size << " 4\na         ACGT\nb         ACGA\n";
    try {
      (void)read_alignment(text);
      check(false, "impossible taxon count " + size);
    } catch (const Error&) {
    } catch (const std::exception&) {
      check(false, "taxon count " + size + " raises phylocore::Error");
    }
  }
}

void test_newick_length_precision() {
  TempDir temp;
  const auto path = temp.path / "small.nwk";
  Tree tree = four_taxon_tree({"a", "b", "c", "d"}, "ab");
  const std::vector<double> lengths{4e-7, 0.123456789, 1.5, 2e-9, 3.0};
  for (std::size_t i = 0; i < lengths.size(); ++i) tree.edges[i].length = lengths[i];
  write_newick(tree, path);
  const auto roundtrip = read_newick(path);
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = i + 1; j < 4; ++j) {
      const auto a = "abcd"[i];
      const auto b = "abcd"[j];
      const auto node = [](const Tree& value, char label) {
        for (std::size_t t = 0; t < value.taxon_count(); ++t) {
          if (value.taxon_labels[t] == std::string(1, label)) return value.taxon_node(t);
        }
        return -1;
      };
      // Each length is written to 10 decimals and a path has at most 3 edges.
      check(near(path_length(roundtrip, node(roundtrip, a), node(roundtrip, b)),
                 path_length(tree, node(tree, a), node(tree, b)), 2e-10),
            "Newick keeps ten decimals of each branch length");
    }
  }
}

}  // namespace phylocore_test
