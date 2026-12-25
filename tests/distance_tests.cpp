#include "test_framework.hpp"
#include "tests.hpp"

#include <array>
#include <random>

namespace phylocore_test {

namespace {

std::array<double, 16> tn93_expected_counts(const std::array<double, 4>& frequency,
                                            double kappa1,
                                            double kappa2,
                                            double distance,
                                            double sample_size) {
  std::array<double, 16> rates{};
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = 0; j < 4; ++j) {
      if (i != j) rates[i * 4 + j] = 1.0;
    }
  }
  rates[0 * 4 + 2] = rates[2 * 4 + 0] = kappa1;
  rates[1 * 4 + 3] = rates[3 * 4 + 1] = kappa2;

  std::array<double, 16> q{};
  double mean_rate = 0.0;
  for (std::size_t i = 0; i < 4; ++i) {
    double row_sum = 0.0;
    for (std::size_t j = 0; j < 4; ++j) {
      if (i == j) continue;
      q[i * 4 + j] = frequency[j] * rates[i * 4 + j];
      row_sum += q[i * 4 + j];
    }
    q[i * 4 + i] = -row_sum;
    mean_rate -= frequency[i] * q[i * 4 + i];
  }
  for (auto& value : q) value /= mean_rate;

  double lambda = 0.0;
  for (std::size_t i = 0; i < 4; ++i) lambda = std::max(lambda, -q[i * 4 + i]);
  std::array<double, 16> transition{};
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = 0; j < 4; ++j) {
      transition[i * 4 + j] = (i == j ? 1.0 : 0.0) + q[i * 4 + j] / lambda;
    }
  }

  std::array<double, 16> probability{};
  std::array<double, 16> power{};
  for (std::size_t i = 0; i < 4; ++i) power[i * 4 + i] = 1.0;
  const double x = lambda * distance;
  double poisson = std::exp(-x);
  for (int iteration = 0; iteration < 200; ++iteration) {
    for (std::size_t i = 0; i < 16; ++i) probability[i] += poisson * power[i];
    std::array<double, 16> next{};
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t j = 0; j < 4; ++j) {
        for (std::size_t k = 0; k < 4; ++k) {
          next[i * 4 + j] += transition[i * 4 + k] * power[k * 4 + j];
        }
      }
    }
    power = next;
    poisson *= x / static_cast<double>(iteration + 1);
    if (iteration > 20 && poisson < 1e-18) break;
  }

  std::array<double, 16> counts{};
  for (std::size_t i = 0; i < 16; ++i) {
    counts[i] = sample_size * frequency[i / 4] * probability[i];
  }
  return counts;
}

}  // namespace


void test_distance_models() {
  const auto alignment = make_alignment({"ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGA"});
  check(near(compute_distance(alignment, "p")(0, 1), 0.05), "p-distance");
  check(near(compute_distance(alignment, "jc69")(0, 1), 0.051744653615213576),
        "JC69 distance");
  check(near(compute_distance(alignment, "k80")(0, 1), 0.05198677610823186),
        "classic K80 distance");
  check(near(compute_distance(alignment, "phylip-k80")(0, 1), 0.05312395241643313),
        "PHYLIP-compatible Kimura distance");

  const auto f84_alignment = make_alignment({
      "ACGTACGTACGTACGTACGT",
      "ACGTACGTACGTACGTACGA",
      "ACGTACGTACGTACGTTCGT",
      "ACGTTCGTACGTACGTTCGA",
  });
  const auto f84 = compute_distance(f84_alignment, "f84");
  check(near(f84(0, 1), 0.05303475015, 1e-9), "F84 distance a-b");
  check(near(f84(0, 2), 0.05315762181, 1e-9), "F84 distance a-c");
  check(near(f84(0, 3), 0.1830953007, 1e-9), "F84 distance a-d");
  check(near(f84(1, 2), 0.1134091054, 1e-9), "F84 distance b-c");
  check(near(f84(2, 3), 0.1137045156, 1e-9), "F84 distance c-d");

  const auto logdet = compute_distance(f84_alignment, "logdet");
  check(near(logdet(0, 1), 0.05068313851, 1e-9), "LogDet distance a-b");
  check(near(logdet(0, 2), 0.05068313851, 1e-9), "LogDet distance a-c");
  check(near(logdet(0, 3), 0.2239699337, 1e-9), "LogDet distance a-d");
  check(near(logdet(1, 2), 0.1013662770, 1e-9), "LogDet distance b-c");
  check(near(logdet(2, 3), 0.1347491252, 1e-9), "LogDet distance c-d");
  check(std::isnan(compute_distance(make_alignment({"AAAA", "NNNN"}), "logdet")(0, 1)),
        "LogDet no-overlap distance is NaN");
  check(std::isinf(compute_distance(make_alignment({"AAAA", "AAAC"}), "logdet")(0, 1)),
        "LogDet zero-frequency distance is infinite");

  auto check_tn93_case = [](const std::array<double, 4>& frequency,
                            double kappa1,
                            double kappa2,
                            double expected_distance,
                            double sample_size,
                            double tolerance) {
    const auto counts = tn93_expected_counts(frequency, kappa1, kappa2,
                                             expected_distance, sample_size);
    SitePatternTable patterns;
    patterns.taxon_count = 2;
    const std::string bases = "ACGT";
    for (std::size_t a = 0; a < 4; ++a) {
      for (std::size_t b = 0; b < 4; ++b) {
        patterns.patterns.push_back(std::string{bases[a], bases[b]});
        patterns.weights.push_back(counts[a * 4 + b]);
        patterns.partitions.emplace_back();
      }
    }
    patterns.validate();
    const auto distance = compute_distance(patterns, "tn93");
    check(near(distance(0, 1), expected_distance, tolerance),
          "TN93 recovers distance from independent expected counts");
  };
  check_tn93_case({0.32, 0.18, 0.27, 0.23}, 3.0, 1.4, 0.37, 20000.0, 2e-4);
  check_tn93_case({0.25, 0.25, 0.25, 0.25}, 1.0, 1.0, 0.10, 50000.0, 2e-4);
  check_tn93_case({0.30, 0.20, 0.25, 0.25}, 0.5, 4.0, 0.80, 50000.0, 5e-4);
  check_tn93_case({0.40, 0.10, 0.30, 0.20}, 5.0, 0.2, 0.05, 100000.0, 1e-4);
  check_tn93_case({0.22, 0.28, 0.31, 0.19}, 2.5, 3.5, 1.50, 100000.0, 1e-3);
  check(std::isnan(compute_distance(make_alignment({"AAAA", "NNNN", "CGGT"}), "tn93")(0, 1)),
        "TN93 no-overlap distance is NaN");

  const auto protein_alignment = make_protein_alignment({
      "ARNDCQEGHILKMFPST",
      "ARNDBQEGHILKMFPST",
      "ARNDZQEGHILKMFPST",
      "ARNDCQEGHILKMFPST",
  });
  const auto jtt = compute_distance(protein_alignment, "jtt");
  check(near(jtt(0, 1), 0.06367419016, 1e-9), "JTT distance a-b");
  check(near(jtt(0, 2), 0.06713436044, 1e-9), "JTT distance a-c");
  check(near(jtt(0, 3), 1e-5, 1e-12), "JTT identical-pair floor");
  check(near(jtt(1, 2), 0.05830326882, 1e-9), "JTT distance b-c");
  const auto pam = compute_distance(protein_alignment, "pam");
  check(near(pam(0, 1), 0.1122220885, 1e-9), "PAM distance a-b");
  check(near(pam(0, 2), 0.1146267628, 1e-9), "PAM distance a-c");
  check(near(pam(1, 2), 0.05467782839, 1e-9), "PAM distance b-c");
  check(std::isnan(compute_distance(make_protein_alignment({"AAAA", "XXXX"}), "jtt")(0, 1)),
        "JTT no-overlap distance is NaN");
  expect_throw([&] { compute_distance(make_protein_alignment({"A", "J"}), "jtt"); },
               "JTT rejects unsupported J state");
  expect_throw([&] { compute_distance(make_alignment({"A", "C"}), "jtt"); },
               "JTT rejects DNA alignment");
  expect_throw([&] { compute_distance(make_protein_alignment({"A", "C"}), "jc69"); },
               "JC69 rejects protein alignment");

  const auto no_overlap = make_alignment({"AAAA", "NNNN"});
  check(std::isnan(compute_distance(no_overlap, "p")(0, 1)), "no-overlap distance is NaN");
  const auto saturated = make_alignment({"A", "C"});
  check(std::isinf(compute_distance(saturated, "jc69")(0, 1)), "saturated JC69 is infinite");
}

void test_distance_alphabet_handling() {
  const auto with_t = make_alignment({"ACGTTCGTAC", "ACGTACGTTC"});
  const auto with_u = make_alignment({"ACGUUCGUAC", "ACGUACGUUC"});
  check(near(compute_distance(with_t, "p")(0, 1), 0.2), "T/A mismatch p-distance");
  check(near(compute_distance(with_u, "p")(0, 1), 0.2),
        "U is read as T under the default DNA alphabet");

  const auto protein = make_protein_alignment({"ACGTACGTAC", "ACGTACGTTC", "ACGAACGTAC"});
  for (const std::string model : {"p", "k80", "f84", "tn93", "logdet"}) {
    expect_throw([&] { compute_distance(protein, model); },
                 model + " rejects protein alignment");
  }
}

void test_f84_impossible_transition_ratio() {
  // These frequencies cannot support ti/tv = 2; PHYLIP 3.697 dnadist resets the ratio.
  const auto alignment = make_alignment({
      "GGAAGCGAAGGGAGGAGTGGAGGGAAAGGCAGAGGAGAGG",
      "GGAAGAGAAGGGAGAAGTAGGGGGGAAGGCAGAGGAAGGG",
      "AGAAGAGAGGGGAGAAGTGGAGGGAAGGGCAGAGGAGAGG",
  });
  const auto matrix = compute_distance(alignment, "f84");
  check(near(matrix(0, 1), 0.210216, 1e-6), "F84 reset ti/tv distance a-b");
  check(near(matrix(0, 2), 0.142281, 1e-6), "F84 reset ti/tv distance a-c");
  check(near(matrix(1, 2), 0.245358, 1e-6), "F84 reset ti/tv distance b-c");
}

}  // namespace phylocore_test
