#pragma once

namespace phylocore_test {

void test_public_api();
void test_taxon_table();
void test_io_and_patterns();
void test_phylip_wrapped_layouts();
void test_distance_matrix_symmetry();
void test_newick_length_precision();
void test_distance_models();
void test_distance_alphabet_handling();
void test_f84_impossible_transition_ratio();
void test_path_operator();
void test_sparse_path_operator();
void test_finite_difference_gradient();
void test_fit_branches();
void test_rooted_operator_adjoint();
void test_unconstrained_fit_noisy_distances();
void test_normal_matrix();
void test_nonnegative_fit_oracle();
void test_fit_convergence_on_noisy_data();
void test_unidentifiable_fit();
void test_fit_sensitivity();
void test_fit_with_missing_distances();
void test_unroot();
void test_nni_neighborhood();
void test_nni_search_recovers_additive_tree();
void test_nni_search_against_enumeration();
void test_nni_incremental_matches_exact();
void test_spr_neighborhood();
void test_spr_search_recovers_additive_tree();
void test_spr_search_against_enumeration();
void test_spr_search_with_missing_distances();
void test_spr_incremental_matches_exact();
void test_tree_builders();
void test_nj_reference();
void test_bionj_reference();
void test_dynamic_nj_reference();
void test_tree_distance_metrics();
void test_property_tree_distance();
void test_degree_two_root_lengths();
void test_consensus();
void test_ensemble_accumulator();
void test_bootstrap_weights();
void test_property_random_tree_operator();
void test_property_label_permutation();
void test_property_missing_distance_oracle();
void test_property_bootstrap_invariants();

}  // namespace phylocore_test
