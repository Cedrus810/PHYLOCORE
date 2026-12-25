#include "test_framework.hpp"
#include "tests.hpp"

#include <iostream>

int main() {
  phylocore_test::test_public_api();
  phylocore_test::test_taxon_table();
  phylocore_test::test_io_and_patterns();
  phylocore_test::test_phylip_wrapped_layouts();
  phylocore_test::test_distance_matrix_symmetry();
  phylocore_test::test_newick_length_precision();
  phylocore_test::test_distance_models();
  phylocore_test::test_distance_alphabet_handling();
  phylocore_test::test_f84_impossible_transition_ratio();
  phylocore_test::test_path_operator();
  phylocore_test::test_sparse_path_operator();
  phylocore_test::test_finite_difference_gradient();
  phylocore_test::test_fit_branches();
  phylocore_test::test_rooted_operator_adjoint();
  phylocore_test::test_unconstrained_fit_noisy_distances();
  phylocore_test::test_normal_matrix();
  phylocore_test::test_nonnegative_fit_oracle();
  phylocore_test::test_fit_convergence_on_noisy_data();
  phylocore_test::test_unidentifiable_fit();
  phylocore_test::test_fit_sensitivity();
  phylocore_test::test_fit_with_missing_distances();
  phylocore_test::test_unroot();
  phylocore_test::test_nni_neighborhood();
  phylocore_test::test_nni_search_recovers_additive_tree();
  phylocore_test::test_nni_search_against_enumeration();
  phylocore_test::test_nni_incremental_matches_exact();
  phylocore_test::test_spr_neighborhood();
  phylocore_test::test_spr_search_recovers_additive_tree();
  phylocore_test::test_spr_search_against_enumeration();
  phylocore_test::test_spr_search_with_missing_distances();
  phylocore_test::test_spr_incremental_matches_exact();
  phylocore_test::test_tree_builders();
  phylocore_test::test_nj_reference();
  phylocore_test::test_bionj_reference();
  phylocore_test::test_dynamic_nj_reference();
  phylocore_test::test_tree_distance_metrics();
  phylocore_test::test_property_tree_distance();
  phylocore_test::test_degree_two_root_lengths();
  phylocore_test::test_consensus();
  phylocore_test::test_ensemble_accumulator();
  phylocore_test::test_bootstrap_weights();
  phylocore_test::test_property_random_tree_operator();
  phylocore_test::test_property_label_permutation();
  phylocore_test::test_property_missing_distance_oracle();
  phylocore_test::test_property_bootstrap_invariants();
  if (phylocore_test::failures != 0) {
    std::cerr << phylocore_test::failures << " test(s) failed\n";
    return 1;
  }
  std::cout << "All PHYLOCORE core tests passed\n";
  return 0;
}
