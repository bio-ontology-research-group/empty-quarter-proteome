# Regional carrier comparisons in Figure 4

Use Python 3.13 with NumPy 2.2, pandas 3 and Matplotlib 3.10. Run from this directory with assertions enabled.

    OPENBLAS_NUM_THREADS=1 python3 analyse.py
    python3 independent.py
    python3 mapping.py
    python3 verify.py
    python3 transfer.py
    python3 matched.py
    python3 figure.py

The compact inputs begin with the regional screen, site differences and species estimates. The three contrast tables contain exact batch-matched site differences in percentage points of mapped reads for each catalogue genome. RS compares root with surface, RD root with subsurface and DS subsurface with surface. The excluded contaminant has zero contribution. The traits table contains the taxonomic strata and regression covariates, exclusion flags and species preferences by contrast and region. Suffix 0 uses all comparable visits and 1 uses complete matched batches. Missing preferences indicate insufficient coverage. The family table gives member genomes. Predictions specifies the training direction, test hit and signed regression slope. Controls contains initial statistics and tree carrier counts for families testable on both sides. Regional fits are described in Supplementary Note S15.2.4 and the [regional analysis](https://github.com/bio-ontology-research-group/empty-quarter-proteome/tree/new-sites-2026-12-20/geography).

The effects table includes the local and outside leading species, signed slopes and differences before and after removing local species, and fractions of positive contributions. Filtered excludes flagged species from the numerator, ranking and regression. Exact restricts the preference regression to matched batches. Read differences always use complete matched batches. Nearby and far refer to the five-site comparisons with the original catalogue. Ranks compares lists of varying lengths. Full indicates that both lists reached the requested length. Benchmarks identifies comparison families and whether the matching used the strength of the first test as well as carrier count. Rows can reuse comparison families. None of these retrospective checks constitutes an independent experiment.

The independent.py script uses training-sites.tsv.gz to drop every species contributing ten or more sites outside the omitted region, then refits the adjusted carrier slope among eligible species inside. This gives disjoint sets of species for the two regressions. The shared catalogue includes all species. Missing slopes reflect insufficient coverage or variation. The mapping.py script uses the parent directory's sample and carrier data to compare denominators on the same matched sites. Positive differences in mapping.tsv favour bare soil. Thresholds refer to the minimum mapped fraction per library. A threshold of zero retains all otherwise eligible libraries.

Run `OPENBLAS_NUM_THREADS=1 python3 coverage.py` after independent.py. The disjoint column uses species eligible only inside each region. Low, median and high give the 2.5th, 50th and 97.5th percentiles over 500 draws from all locally eligible species with the same counts by stratum and carrier status. These comparisons describe sensitivity to composition. They do not estimate causal effects.

Run `python3 neighbours.py` separately for the within-genome comparison in Supplementary Note S15.2. The 373 original pairs contribute two genes each. The table gives their recorded annotations and immediate upstream genes, with signed gaps in bases (negative for overlap). The two rules use annotation combinations or membership in the focal sequence family to rank the genes by upstream enzyme frequency in other orders. Accuracy is conditional on one member having the enzyme neighbour. These targets were chosen retrospectively.

Figure 4 uses the original unrestricted selection. Run transfer.py after independent.py using SciPy, NumPy and pandas. The genera table is the genus field in Supplementary Data 1. The total-read tables are site differences from the same matched samples as their mapped counterparts. The attrition table contains archived directions and refit statistics for the original 986 associations. Columns 303 and 304 indicate same-direction retention in the first two tests for dual detection and binary detection. The other refits use all three tests.

The species column of transfer.tsv removes training-eligible species, with test preferences batch matched and flagged genomes excluded. The carrier_genus column additionally excludes test carriers sharing an assigned genus with a training carrier. Unnamed genera remain. The named_genus column requires all test species to have an assigned genus absent among all training-eligible species. The zero column requires zero qualifying training sites. The components join associations by overlapping carrier sets. Their counts depend on the overlap threshold.

Run matched.py before figure.py. It samples species within taxonomic strata and carrier status from the batch-matched, filtered regional pool, sharing random ranks across families. The central 95% of draws describes coverage sensitivity. It is not a confidence interval. Archived earlier figures used the original unrestricted comparisons alone.
