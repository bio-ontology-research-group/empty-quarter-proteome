Sensitivity analyses of the habitat markers (revision, 2 December 2026)

Published sets (from ../habitat_tests_by_family.tsv.gz and ../rp_real.tsv.gz): two-test markers (screen and tree test,
q < 0.05, same variable and sign; 1,295 families, 1,453 family-variable rows), three-test markers (in addition the robust
permutration test with the same sign; 867 families: RS 200, RD 320, DS 86, km 372), stable three-test markers (three-test
and site_both >= 0.9; 154 families). "Returned again" always means: same habitat variable and same sign as published.
RS root-adjacent vs surface, RD root-adjacent vs subsurface, DS subsurface vs surface, km transect position.

Scripts (in ..): sens_prefs.py (preferences under each variant), sens_tree_markers_cov.py (tree test with extra covariate
contrasts), sens_compare.py (one rerun against the published sets), sens_support.py (support over repeated draws).
The screen, tree test and permutation test were run unchanged (habitat_markers.py md5 b325c5cea5b96e048524481744a4bc51,
tree_markers.py 83663c593cc820b653f08d040c298401, robust_permutration.py bb5eb94a822b591bafd61fa263daa8a6):
  python3 sens_prefs.py IN RUN [variant options]
  python3 habitat_markers.py RUN RUN/main --cov completeness,contamination,size --cov-both --perm 0 --splits 0
  python3 tree_markers.py RUN bac120.tree ar53.tree RUN/main.tsv.gz RUN/tree
  python3 robust_permutration.py RUN RUN/rp --se species_pref_se.tsv --workers 180          (runs pass, pass90, pass90c5, shift)
  python3 sens_compare.py habitat_tests_by_family.tsv.gz rp_real.tsv.gz LABEL RUN/main.tsv.gz RUN/tree.tsv.gz [RUN/rp.tsv.gz|none] [VARS]
  python3 sens_support.py habitat_tests_by_family.tsv.gz rp_real.tsv.gz LABEL OUT RUN_1 ... RUN_n
Variant options of sens_prefs.py per run label:
  pub       --published                               (published preferences; reproduces 10,489 / 3,539 / 1,295)
  base      (none)                                    (preferences recomputed; screen 10,488, two-test 1,295)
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
  shift     --published --shift 1.0   (1 added to every compartment preference)
  blk3_i, blk10_i   --block 3|10 --seed i  (i = 1..100; blocks of 3 or 10 neighbouring sites drawn with replacement,
            transect position recomputed from the drawn sites)
Seeds: thinning numpy default_rng(500000 + i); blocks default_rng(700000 + 1000 * B + i); permutation test seed 17 (default).
Compartment-only variants keep the published transect position, so their km rows equal the published km markers.

Tables
gunc_pass_screen_estimands.tsv   published markers returned by the published passing-genome screen (_pass columns) under
                                 four estimands; "same variable, same sign" gives 994 of 1,295; the manuscript's 1,030 is
                                 "marker family that is in the 6,837 replicated screen families for any variable"
runs_vs_published.tsv.gz         one row per run and variable (and 'any' = union over the variables of the run): families
                                 returned by screen, tree, two tests, three tests (permutation test rerun only for pass,
                                 pass90, pass90c5, shift), and how many of the published 1,295 / 867 / 154 were returned again
                                 by the two tests (_returned_two) and by all three (_returned_three); pub_two_any_overlap =
                                 published two-test families that are two-test families of the rerun for any variable (the
                                 estimand of batch_marker_overlap.py: 266 of 832); r_screen_t correlation of screen t with published
runs_vs_published_subsets.tsv    the same, union restricted to the compartment contrasts (any_compartment; published 832
                                 two-test, 521 three-test, 38 stable) or to the root contrasts RS, RD (any_root; 586, 444, 36)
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
                                 (also a positive standard error). Five genomes (48PRr1__SemiBin_103, _112, _129, _188, _49)
                                 are tips of both the bacterial and the archaeal tree and enter the tree tests twice.
logs/                            preference agreement with the published values (prefs_*.log, thin_prefs_r.txt) and tree-test
                                 summaries (tree_*.log)
