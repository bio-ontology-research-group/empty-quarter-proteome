# Screen rebuilt in one pass

clean.sbatch reruns the three tests with preferences from comparisons within laboratory batches at full precision and with the 388 flagged genomes excluded (revision/flags/mag_exclusion_union.txt added to the excluded genomes). It runs revision/batch/refit.py, robust.py, full_robust.py and compare.py on the extended inputs.

* robust_full_RD.tsv.gz, robust_full_RS.tsv.gz, robust_full_DS.tsv.gz: statistics of every eligible family for root-adjacent against subsurface, root-adjacent against surface and subsurface against surface soil. three_tests marks the markers.
* clean_RD_markers.tsv, clean_RS_markers.tsv, clean_DS_markers.tsv: the 189, 121 and 39 markers.
* matched_marker_counts.tsv, matched_distinct_families.tsv, matched_preferences_summary.tsv, robust_full_counts.tsv: counts and overlap with the original screen.
* cleanchina.py, cleanchina.sbatch: search of the rebuilt root versus subsurface markers in the 1,701 Northwest China genomes. The comparison among related species is in study/source-data/external (clean_species.py).
