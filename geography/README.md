# Does selection transfer between regions of the transect?

Run the [public package setup](../current/README.md) with assertions enabled. From this directory use `python3 verify.py` to recount the campaign results and all geographic decisions from the compact tables. No cluster access is needed for this check. [The prospective protocol](../protocol/README.md) concerns a different question and uses no regional results as new observations.

## Interpret the results

The [analysis plan](plan.md) was written locally before these regional refits. It is retrospective. The tag records completed analyses. All 59 sites contributed to the original study and the fixed catalogue. We held out each region in folds.tsv in turn, retaining every sample at a site together. Neither the training sets nor the protein families are independent replicates.

Each row of results.tsv gives an omitted region, comparison and rule. RS compares root with surface, RD root with shallow subsurface, DS shallow subsurface with surface, and km is position. The all rule includes every three-test training discovery. The selected rule additionally applies the full sensitivity and stability requirements within training. Count associations, so the same family can enter more than one contrast. Never sum across omitted regions to estimate independent replication.

* discoveries counts all predictions, including those without a usable test.
* testable counts predictions with all three adjusted probabilities available in the omitted region.
* agree counts testable predictions with the same adjusted within-group slope sign. recur requires all three tests with adjusted probabilities below 0.05 in that direction.
* complete counts testable predictions with estimable slopes in all four omissions of consecutive groups of sites. positive counts those with positive signed slopes throughout these omissions.
* median gives the median signed slope among testable predictions. omit1 to omit4 give medians after leaving out successive groups from west to east, among estimable slopes in that subset. Group sizes are 5, 5, 5 and 5 (4 last in the east). These are sensitivity checks, not confidence limits.

The rows of predictions.tsv retain training statistics and decisions, and columns starting test_ refer to the omitted region. The t, tree and perm columns and q, tq and pq give statistics and adjusted probabilities in test order. Carriers counts tree tips in the second test. The signed column multiplies the coefficient of carrier status by the training direction. Its units are log10 abundance differences or kilometres. Per-association omissions use the same sign. Missing values denote unavailable estimates. No test-region selection or reordering enters training.

In ranking, per-comparison tables list training discoveries in catalogue order. The eligible column combines quality and exact batch (three tests), stringent mapping, two kit definitions and each campaign omission (first two tests). For each remaining set, support.tsv records a binary string in eligible row order for every draw. Read signs as text to preserve leading zeroes. A one means the first two tests retained support in the training direction. All 100 draws enter each count. In predictions.tsv the suffixes 0 and 1 on site and block denote repeated and distinct site eligibility. The distinct block criterion applies only to position. Empty selections remain in results.tsv.

## Repeat from survey inputs

Use a fresh checkout, the [extended inputs](../current/README.md) and Linux with g++ and OpenMP. Run on a compute node with 64 GB RAM and 12 CPUs. These commands start in geography. They regenerate the tables in place. The engine reuses existing fits, so start with an empty fits directory. The rank script uses fork and worker completion order can vary. Compare support by region, key, kind, seed and distinct status.

```bash
bash ../current/fetch.sh
src=../current/analysis/revision/null
g++ -shared -fPIC -O3 -fopenmp "$src/sparse_rlm.cpp" -o "$src/sparse_rlm.so"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=2
python3 baseline.py
python3 engine.py
python3 audit.py
OMP_NUM_THREADS=1 JOBS=11 python3 rank.py
python3 testfold.py
python3 coverage.py
python3 evaluate.py
python3 verify.py
```

The baseline check compares full-survey preferences with rounded archived values at positive coverage and checks both initial tests on archived preferences. Regional refits use the unrounded abundances, the archived membership matrix and fixed genome quality exclusions in excl_pass90.txt. The full-survey preferences loaded by the original modules do not enter these fits. The first two tests use the archived stability model. The third uses fresh site errors and rate permutations. Multiple testing uses each test's full eligible set within each comparison. Seeds are explicit in engine.py and rank.py. No attempt is made to tune thresholds by region.

The supplied refined.npz is the sample-by-genome matrix for the stringent mapping sensitivity. The optional prep.py rebuilds this matrix from the original per-library coverage tables given their directory in EQ_COVERAGE. Those upstream tables are outside this compact release. The other scripts require no access to them. EQ_ROOT can point to an existing extended analysis directory. These procedures begin with derived survey data and do not assemble genomes from reads.

## Execution note

The first evaluation stopped on an unavailable comparison. In the eastern test region, 10, 11 and 7 sites contributed the RS, RD and DS pairs. Only 5, 4 and 0 species respectively met the ten-site criterion and all were in distinct taxonomic strata within each comparison. The final code emits explicit unavailable tests and missing slopes for these cases. No threshold, ranking, training fit or fold changed. Zero recurrences with zero testable associations convey no information about agreement. The initial test fits ran separately while training was in progress. Evaluation used the fixed training predictions.

The coverage table gives all training and test denominators before prioritisation. The paired_or_position column counts contributing sites for the comparison, species counts those with at least ten such detections, strata counts represented taxonomic groups and five_each counts families with at least five carriers and five non-carriers among these species before tree filtering. The last two columns count families with all three tests and those passing the screen in that region, irrespective of direction or selection in any other set.
