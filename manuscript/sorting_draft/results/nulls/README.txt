Null calibration of the habitat marker rule, rerun on the pruned trees, 3 December 2026 (scripts in ../../)
habitat_null_by_simulation.tsv, habitat_null_summary.tsv   null_sim.py at phylogenetic share 0.9 and 0.95, SIM 1-30 each
        (--keep-markers); screen, tree and both per variable, sums, unique families (both_unique)
gene_null_by_run.tsv, gene_null_summary.tsv   gene_null_sim.py: families simulated on the trees (threshold on a Brownian
        liability, real carrier numbers per domain), heritability 1.0 / 0.9 / 0.8, 50 runs each, tested against the observed
        preferences; matched_* = BH over as many families as the real screen tested (no scaling)
permutation_null_by_permutation.tsv, permutation_null_summary.tsv, permutation_null_check.txt   perm_nulls.py, 100
        permutations: screen (habitat permuted within taxonomic families), tree (random signs and shuffle of contrasts),
        joint_tree (tree test on the screen's permuted habitat), agree (screen_i with tree_i), agree_joint (screen_i with
        joint_i); perm 0 = real data (check)
recounts.txt, recounts_null_experiments.tsv, recounts_cooccurrence_groups.tsv.gz   null_recounts.py: maxima of the earlier
        simulation experiments, BH pooled over the four variables, Jaccard co-occurrence groups of the 871 / 155 markers
tree_calibration.tsv   tree_calibration.py: tree test under independent habitat (share 0), OLS, HC0 standard errors, lambda 0
        added to the grid; 3 simulations x 4 variables, all families in >= 20 species
Note (3 December 2026): part (a) of recounts.txt and recounts_null_experiments.tsv list the benchmark simulations finished when
        the tables were written (16 of 120); ../rp_benchmark/sim_summary_*.tsv are still those of the run before the trees
        were pruned. Both are replaced when the benchmark rerun ends.
