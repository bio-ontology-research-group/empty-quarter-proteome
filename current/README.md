# Do protein families retain their habitat associations across species in desert soils?

This directory contains the analysis for the December 23, 2026 revision. The screen rebuilt in one pass with comparisons within laboratory batches and flagged genomes excluded is in [analysis/revision/batch/rebuild](analysis/revision/batch/rebuild/README.md). Start with the numerical checks below. The two levels of reproduction use the same scripts, with additional inputs for the extended checks.

## Public checks

Run these commands in this directory with Python 3.13 on Linux. The version pins record the analysis environment. Use a disk-backed temporary directory for larger runs.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum --quiet -c public.sha256
python verify.py
```

The script works in a temporary copy and stops on a failed check. It requires no network after installation. Keep assertions enabled. To save Supplementary Figure S6 and its underlying site estimates, follow the [carrier analysis instructions](study/source-data/README.md).

| Question | Starting data | Expected result |
|---|---|---|
| Which associations met the retrospective rule? | [Ranked comparisons](analysis/revision/rank/) | 32 associations in 30 families |
| How often did they recur across campaigns? | [Campaign statistics](analysis/revision/flags/campaign.tsv) | 14 of 18 geographic and 2 of 12 testable compartment comparisons |
| Which geographic associations survived omission of the easternmost 19 sites? | [Block omissions](analysis/revision/rank/omit.tsv) | M05, M12, M32, M45 and M128 |
| How much did genomes with the ordered pair contribute? | [Carrier and library tables](study/source-data/) | 0.53 percentage points across 41 sites after excluding flagged genomes from both totals and 1.11 with all carriers |
| How sensitive was the comparison to geography? | [Paired read shares](study/source-data/site-differences.tsv) | Both contribution criteria held in all 32 ten-site omissions and 17 of 41 individual sites |
| Which paired proteins carry the sequence patterns? | [DUF305 pairs](study/tests/P123/local.tsv) | MxxHH in 56 of 56 focal and 0 downstream, lipobox pattern in 0 focal and 37 downstream |
| Do repeats in corresponding positions resemble one another? | [DUF1529 alignment](study/tests/P275/aligned) | 6,053 versus 2,904 identities in 9,504 comparisons per orientation |
| Do sequences distinguish other neighbours? | [Exchanger repeats](study/tests/P036/review/selection.tsv) and [YciI comparisons](study/tests/P053/results.csv) | Both repeats match TSxxE in 40 versus 0 of 41 orders. The closest sigma sequence identifies the focal neighbour in 35 of 35 genomes |
| Do the root and subsurface associations recur in a second desert? | [Northwest China tables](study/source-data/external/) | Carriers differ from related species in the Rub' al-Khali direction for 101 of 143 testable families and 46 of 90 matched families |
| Can RNA estimates be recovered from counts? | [Supplementary Data 5](data/SupplementaryData5.zip) | All 2,398 matched sets and the primary estimates agree with the stored results |

The public analysis reconstructs the campaign flags from adjusted probabilities, the rank cutoff from stored support, the Negev controls from matched gene properties and the primary RNA estimates from first-read counts. The code refits species-level models and site bootstraps and distinguishes mapped-read and total-read denominators. Public sequence checks use the recorded locus calls, scores and alignments.

The campaign groups share 50 sites. Across all associations selected in campaigns 1, 3 and 5, 36 of 223 testable geographic associations and 8 of 444 testable compartment associations recurred in campaigns 2 and 4. The shortlist used information from all campaigns. Its recurrence rates describe sensitivity within the survey. They cannot estimate prospective replication.

## Extended checks

The extended package requires access to IBEX project c2014, SSH, rsync, GNU tar, zstd, HMMER 3.4 and about 22 GB of free disk space. Use a fresh checkout. Run the computation on a workstation or in a scheduled allocation. On IBEX, run the verification script in a compute allocation.

```bash
IBEX_USER=your_kaust_id bash fetch.sh
python verify.py --extended
```

Set `IBEX_HOST` to an SSH alias if needed. If you have an authorised local copy of the three archives, run `bash fetch.sh /path/to/archives` instead. The script checks the [archive hashes](bulk.sha256) before extraction and the [file hashes](inputs.sha256) afterwards. Existing inputs are preserved. A conflicting local file fails verification.

The extended run recomputes multiple-testing adjustments from fitted statistics, recounts the batch and campaign tests and checks exclusion flags, the companion comparison and ordered carrier membership. It reconstructs the site means, expression inputs and Figures 1, 2 and 3 and Supplementary Figure S6. It reruns the repeat and exchanger alignments, YciI comparison and lipobox counts from sequence data. The expected batch union is 414 families, including 150 retaining the same contrast and direction. The comparison with the companion study uses 66 KEGG identifiers and 11,364 member genes.

## Analysis files and scope

* [Study index](study/questions.tsv) lists 288 exploratory questions. The status describes the outcome of each analysis. An entry labelled supported is a result under that comparison's criteria. Selected analyses are reported in the paper. Directories under [study/tests](study/tests/) use the corresponding numbers. Some questions reuse earlier inputs or have no separate program.
* [Original analyses](analysis/sorting_draft/) contain the species preferences, habitat screen, phylogenetic tests, simulations and annotation analyses. [Revised analyses](analysis/revision/) contain batch matching, rank, gene context, fitness, masking, RNA and sensitivity calculations. The historical Makefile includes manuscript and cluster targets that require their original environment. Use `verify.py` for the tested entry points.
* [Supplementary Data](data/) contain the accession index (1), the family tests (2), ranked comparisons (3), neighbour results (4), Negev counts (5), locus, functional group and study-specific prediction tables (6) and the Northwest China results per family (7). The family statistics (2) cover all tested families. Public files include the [habitat marker list](analysis/sorting_draft/results/habitat_marker_candidates.tsv.gz).
* The Empty Quarter shotgun data are indexed by [ENA PRJEB125153](https://www.ebi.ac.uk/ena/browser/view/PRJEB125153). The [RNA scripts](analysis/revision/discovery/) map all reads of the 24 Negev libraries (fetch.sh, map.sbatch, count.py) and estimate the ratios (analyse.sbatch). The public RNA check starts from the gene counts of all reads.
* Raw reads, full assembly and structure databases, the source GSPA prediction atlas and external executables are separate dependencies. Study-specific prediction terms are included. Upstream extraction scripts document original cluster layouts and require local paths, software and reference data. Some exploratory comparisons depend on externally acquired reference sequences and profiles. The verification commands cover the analyses specified above. They do not reconstruct the catalogue from raw reads or rerun every exploratory script.

The [regional carrier comparisons](study/source-data/regions/README.md) include all derived inputs for Figure 3. The [Northwest China comparison](study/source-data/external/README.md) includes the analysis plan fixed before read mapping, the derived tables and the code for Figure 4 and Supplementary Tables S22 to S24. The compact verification runs both the original and revised species regressions.
