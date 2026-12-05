Sensitivity analyses of the habitat markers (soil cohort on the pruned trees)

Published sets (from ../habitat_tests_by_family.tsv.gz and ../rp_real.tsv.gz): two-test markers (screen and tree test,
q < 0.05, same variable and sign; 1,313 families, 1,468 family-variable rows), three-test markers (in addition the robust
permutration test with the same sign; 875 families: RS 207, RD 317, DS 81, km 381), stable three-test markers (three-test
and site_support >= 0.9; 154 families). "Returned again" always means: same habitat variable and same sign as published.
RS root-adjacent vs surface, RD root-adjacent vs subsurface, DS subsurface vs surface, km transect position.

Current publication outputs are revision_membership.tsv.gz, revision_block3_by_marker.tsv.gz,
revision_block10_by_marker.tsv.gz and ../generated/sensitivity_counts.tsv. Their compartment
baseline is 521 markers (37 stable), and their transect baseline is 381 (119 stable).
The detected-species CLR uses each library's detected species as its reference and retains
the union-detection pairing rule. Root-only and visit-balanced variants change transect position.

Historical runs retained for provenance (the counts and commands below describe their original
full-catalogue cohorts, before exclusion of the contaminant; they do not supply the publication tables):

Scripts (in ..): sens_prefs.py (preferences under each variant), sens_tree_markers_cov.py (tree test with extra covariate
contrasts), sens_compare.py (one rerun against the published sets), sens_support.py (support over repeated draws).
The screen, tree test and permutation test were run with the scripts of this folder:
  python3 sens_prefs.py IN RUN [variant options]
  python3 habitat_markers.py RUN RUN/main --cov completeness,contamination,size --cov-both --perm 0 --splits 0
  python3 tree_markers.py RUN bac120.tree ar53.tree RUN/main.tsv.gz RUN/tree
  python3 robust_permutration.py RUN RUN/rp --se species_pref_se.tsv --workers 180          (runs pass, pass90, pass90c5, shift)
  python3 sens_compare.py habitat_tests_by_family.tsv.gz rp_real.tsv.gz LABEL RUN/main.tsv.gz RUN/tree.tsv.gz [RUN/rp.tsv.gz|none] [VARS]
  python3 sens_support.py habitat_tests_by_family.tsv.gz rp_real.tsv.gz LABEL OUT RUN_1 ... RUN_n
Variant options of sens_prefs.py per run label:
  pub       --published                               (published preferences; reproduces 10,489 / 3,560 / 1,307)
  base      (none)                                    (preferences recomputed; two-test 832 of the 833 of the compartment contrasts)
  pass      --published --exclude gunc_pg3_not_pass.txt      (1,119 genomes flagged or unscored by GUNC set to missing)
  pass90    --published --exclude excl_pass90.txt            (also completeness < 90%: 3,077 genomes excluded)
  pass90c5  --published --exclude excl_pass90c5.txt          (also contamination >= 5%: 3,444 genomes excluded)
  wb        --batches library_batches.tsv --within-batch      (as batch_checks.py; ties between equally large shared batches,
            1, 3 and 3 visits for RS, RD, DS, broken alphabetically; batch_checks.py broke them by set order, which varies)
  wb_known  --batches library_batches.tsv --within-batch --drop-unknown-kit  (35 libraries without a recorded extraction kit left out)
  thin1..25 --batches library_batches.tsv --thin-batch i      (per contrast and site, as many visits dropped at random as
            the within-batch restriction drops there; all replicates of kept visits used)
  clr       --transform clr        clrdet  --transform clrdet        renorm  --renorm
  refined   --refined DIR --gate 0.1   (Bowtie2 >= 95% identity product EQ-COVERM-REFINED-v1.0.0, refined_coverm_profiles.tar.gz;
            abundance = mean depth over summed mean depth of the library, genomes < 10% covered set to 0; transect position published)
  g0        --published --exclude excl_no_dt.txt  (586 genomes without a gRodon estimate removed; baseline for g1, g2)
  g1        as g0, covariates completeness,contamination,size,log_dt in the screen (--cov) and TREE_COVS in sens_tree_markers_cov.py
  g2        as g1 plus n16S (number of 16S genes found in the genome; 75% of genomes have none, a weak operon proxy)
            log_dt = log10 of the gRodon 2.7.3 predicted minimal doubling time (genome_traits.tsv doubling_time_h)
  g0c90, g1c90  as g0 and g1 on the genomes at least 90% complete
  shift     --published --shift 1.0   (1 added to every compartment preference)
  blk3_i, blk10_i   --block 3|10 --seed i  (i = 1..100; blocks of 3 or 10 neighbouring sites drawn with replacement,
            transect position recomputed from the drawn sites)
Seeds: thinning numpy default_rng(500000 + i); blocks default_rng(700000 + 1000 * B + i); permutation test seed 17 (default).
Compartment-only variants keep the published transect position, so their km rows equal the published km markers.

Tables
runs_vs_published.tsv.gz         one row per run and variable (and 'any' = union over the variables of the run): families
                                 returned by screen, tree, two tests, three tests (permutation test rerun only for pass,
                                 pass90, pass90c5, shift), and how many of the published 1,307 / 871 / 155 were returned again
                                 by the two tests (_returned_two) and by all three (_returned_three); pub_two_any_overlap =
                                 published two-test families that are two-test families of the rerun for any variable (the
                                 estimand of batch_marker_overlap.py: 274 of 833); r_screen_t correlation of screen t with published
runs_vs_published_subsets.tsv    the same, union restricted to the compartment contrasts (any_compartment; published 833
                                 two-test, 516 three-test, 38 stable) or to the root contrasts RS, RD (any_root; 586, 442, 36)
thin_*, block3_*, block10_*      sens_support.py output: _by_marker one row per published marker and variable with the share of
                                 draws returning it (two tests, same variable and sign) and its three-test / stable flags;
                                 _summary counts at >= 50% and >= 90% of draws per variable and as unique families; _per_run
                                 markers per draw
rp_info_*.tsv                    species, tip extension and families significant in the permutation test of those runs
species_pref_denominators.tsv.gz per species genome and habitat variable: published preference, number of sites from which it
                                 is estimated (sites with a finite per-site preference; for km sites where detected), number of
                                 site visits behind it (visits with both compartments sampled and the species detected in
                                 either; for km site-visits where detected), and whether it enters the screen (>= 10 sites,
                                 finite, completeness known), the tree test (also a tip of a tree) and the permutation test
                                 (also a positive standard error). Written before the trees were pruned; the
                                 columns do not depend on the pruning.
growth_covariate.txt             markers of the root contrasts returned with and without the predicted doubling time as covariate,
                                 on all genomes with a prediction (g0, g1, g2) and on those at least 90% complete (g0c90, g1c90)
growth_complete.tsv              growth_complete.py: predicted doubling time, ribosomal genes found and correlation with the root
                                 preferences by genome completeness
logs/                            preference agreement with the published values (prefs_*.log, thin_prefs_r.txt) and tree-test
                                 summaries (tree_*.log)
