Validation of robust_permutration.py against the released R code (2 December 2026)

Upstream: repermulize, https://github.com/pbradleylab/repermulize, commit e97d17948f01b44f8709a62a5df39c2ce0940150
(17 Nov 2026, "added roxygen2 documentation"). The clone used on 24 Nov 2026 is at this commit, and on 2 Dec 2026 it was
still the head of main, so the test code has not changed since the published run.
R side: R 4.4.0 (Shaheen III module cray-R/4.4.0), repermulize 0.0.1.1, ape 5.8.1, castor 1.8.8, phylolm 2.6.5,
MASS 7.3-60.2, dplyr 1.2.1, purrr 1.2.2, tibble 3.3.1, future 1.82.0, pbapply 1.7.5, Rcpp 1.1.2 (CRAN, 2 Dec 2026).
The synthetic check of 24 Nov 2026 used R 4.5.0 with castor 1.8.8, phylolm and ashr 2.2 (CRAN, 24 Nov 2026).
Python side: Python 3.11 with numpy, scipy, pandas and Biopython (conda environment "mapping" of the project).
Note: repermulize's NAMESPACE imports nothing and permutrate() calls map_dbl() unqualified, so purrr must be attached.

Files
  prep_subset.py   family subset, species and preferences per habitat variable, joined tree (the R code takes one tree)
  py_subset.py     Python test on the subset (two trees as in the paper, or the joined tree); seed 17 reproduces the paper
  r_subset.R       released R code (repermulize_wrapper) on one variable of the subset, joined tree; seeds 1 and 2
  compare_rp.py    correlations of t and -log10 P, calls at the paper's P cutoff, candidate markers kept
  synthetic_20261124/  the synthetic check of 24 Nov 2026 (scripts from the session folder, paths made arguments;
                   mini2/ inputs; rep_r_20261124.tsv.gz the R output of that day; cmp_synthetic.py the Python side)
Results: ../results/rp_validation/ ; summary: ../results/robust_permutration_validation.txt

Commands (2 Dec 2026; IN = the six test inputs: q4_species_pref.tsv, genome_traits.tsv, og_by_species.tsv.gz,
bac120.tree, ar53.tree, taxonomy_r232.tsv; SE = species_pref_se.tsv from ../species_pref_se.py IN SE 200, also in
../results/rp_validation/species_pref_se.tsv.gz)
  python3 prep_subset.py IN SE ../results/rp_real.tsv.gz ../results/habitat_marker_candidates.tsv.gz prep
  # one 192-core node each (Shaheen III):
  for V in RS RD DS km; do for S in 1 2; do
    Rscript r_subset.R RLIB prep/joined.tree prep/pheno_$V.tsv prep/og_subset.tsv.gz prep/subset.tsv $V $S 180 out/r_${V}_s$S.tsv
  done; done
  python3 py_subset.py .. robust_permutration IN SE prep/subset.tsv out/py2_s17.tsv --seed 17 --workers 180
  python3 py_subset.py .. robust_permutration IN SE prep/subset.tsv out/py2_s18.tsv --seed 18 --workers 180
  python3 py_subset.py .. robust_permutration IN SE prep/subset.tsv out/pyj_s17.tsv --tree prep/joined.tree --seed 17 --workers 180
  python3 py_subset.py .. robust_permutration IN SE prep/subset.tsv out/pyj_s18.tsv --tree prep/joined.tree --seed 18 --workers 180
  python3 py_subset.py .. robust_permutration_fixed IN SE prep/subset.tsv out/pyfix_s17.tsv --seed 17 --workers 180
  python3 compare_rp.py prep ../results/rp_validation py2_s17=out/py2_s17.tsv py2_s18=out/py2_s18.tsv \
      pyj_s17=out/pyj_s17.tsv pyj_s18=out/pyj_s18.tsv pyfix_s17=out/pyfix_s17.tsv \
      r_s1=out/r_RS_s1.tsv,out/r_RD_s1.tsv,out/r_DS_s1.tsv,out/r_km_s1.tsv r_s2=out/r_RS_s2.tsv,out/r_RD_s2.tsv,out/r_DS_s2.tsv,out/r_km_s2.tsv
  # synthetic check
  Rscript synthetic_20261124/rep_cmp.R RLIB synthetic_20261124/mini2 rep_r.tsv
  python3 synthetic_20261124/cmp_synthetic.py .. synthetic_20261124/mini2 synthetic_20261124/rep_r_20261124.tsv.gz
