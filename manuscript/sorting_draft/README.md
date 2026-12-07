# Code and result tables of the paper on habitat sorting of protein families

This folder holds the analysis scripts, the compact result tables and the build rules of the manuscript
`../sorting_draft.tex` (species of the Rub' al-Khali desert sort among soil compartments, and protein families,
including families without assigned function, follow the habitat preference of their carrier species). The
figures are written to `../figures/sorting/`. `INPUTS.md` lists every input file with its origin, size and
checksum; `results/README.txt` describes every result table.

## How to rebuild

```
conda env create -f environment.yml
conda activate eq-sorting-draft
make                         # quick tests, screen/tree, summaries, figures, strict checks and PDF
make clean && make           # exercise the complete downstream rebuild from committed inputs
make analyses                # complete analysis graph, for compute nodes without TeX
make checks                  # inspect frozen result tables and every registered manuscript number
make verify-tests            # require regenerated screen/tree tables to match the reported results
make paper                   # main paper with supplement, and standalone supplement
make composition             # per-study and per-lineage composition bootstraps
make cluster                 # print upstream Slurm commands
```

Run analyses under a Slurm allocation on a compute cluster. The demonstrated revision used Shaheen III,
account k10018, partition workq, with the mapping environment under `/project/k10018/sw` mounted by
`/project/k10018/sw/sqsh/with-sqsh`. The environment versions are recorded in the run receipts. Figure and TeX
builds use the dependencies in `environment.yml`; latexmk and a complete TeX installation are also required.
Set `TMPDIR` to a writable project-local work directory. On compute nodes without TeX, run
`make clean && make analyses`, then transfer the regenerated outputs and run `make paper` on the TeX host.
The default `make` runs both stages when all dependencies are available.

The default build starts from the committed habitat-test inputs and retained upstream result tables. It
regenerates screen and tree statistics, overview summaries, composition bootstraps, DNA-repair comparisons, population and mutation summaries, publication tables, figures and PDFs, then compares
family identifiers, missing values, statistics and significance calls against the reported primary tables.
A clean build deliberately retains expensive upstream products: robust-permutation, bootstrap, simulations,
read profiles, sequence searches and gene-context extraction. Their scripts and exact input requirements are
listed below. `make clean` removes only downstream products with complete recipes and leaves scientific
source data intact. Missing inputs or incomplete resampling draws fail the build.

The abundance matrix, sample design, laboratory batches and genome exclusion list are supplied for preference
and resampling analyses. `excluded_genomes.txt` removes the laboratory-contaminant genome from soil association
phenotypes, comparative composition, DNA repair and population analyses; the full catalogue remains the reference for resource counts.
`revision_sensitivity.py` recomputes transect preferences under abundance transformations, root-only samples,
balanced visits and campaign omissions. Stringent mapping additionally requires the data-paper coverage
profiles. Published genome sequences and the gene-level release crosswalk supply the upstream locus extraction.

## Results and figures, the scripts that make them and their inputs

| Result or figure | Script | Inputs | Command |
|---|---|---|---|
| Screen within taxonomic families (Table 1, `t_*`, `q_*` of habitat_tests_by_family) | habitat_markers.py | six inputs | `python3 habitat_markers.py INPUT out --cov completeness,contamination,size --cov-both --perm 100 --splits 30` |
| Replication across halves of the lineages (Fig. 3c; lineage_replication.tsv) | habitat_markers.py, marker_summaries.py | six inputs | `--perm 1 --splits 30` instead of `--perm 100 --splits 30`, then `make summaries` |
| Test on the phylogenetic tree (`*_tree`) | tree_markers.py | six inputs, screen output | `python3 tree_markers.py INPUT INPUT/bac120.tree INPUT/ar53.tree out.tsv.gz tree` |
| Input trees with every genome in the tree of its own domain (inputs/bac120.tree, inputs/ar53.tree) | prune_duplicate_tips.py | the two FastTree trees, taxonomy | `python3 prune_duplicate_tips.py bac120.tree ar53.tree INPUT/taxonomy_r232.tsv out` |
| Robust permutation test (rp_real.tsv.gz) | robust_permutration.py | six inputs | cluster; `make permutation` prints it |
| Site and block resampling (`site_*`, `block_*`; site_resample_summary.txt, site_resample_intervals.tsv) | site_resample.py, site_resample_collect.py, site_resample.sbatch, marker_summaries.py | six inputs, abundance matrix, design.tsv | cluster; `make siteboot` |
| Null and planted simulations (null_summary.tsv, planted_simulation_summary.tsv, planted_simulation_by_setting.tsv, rp_benchmark/) | null_sim.py, plant_sim.py, plant.sbatch, plant_summary.py, rp_plant_sim.py, rp_sim_summary.py | six inputs | cluster; `make nulls`, `make planted` |
| Per-family result table (habitat_tests_by_family.tsv.gz): screen, tree test and resampling columns from a new run, the other columns kept | assemble_tests_table.py | screen and tree-test output, siteboot_by_family.tsv.gz of site_resample_collect.py, the existing table | `python3 assemble_tests_table.py results/habitat_tests_by_family.tsv.gz screen.tsv.gz tree.tsv.gz siteboot_by_family.tsv.gz out.tsv.gz` |
| Overlap of the screen with the other analyses (marker_intersections.tsv) | marker_intersections.py | habitat_tests_by_family | `python3 marker_intersections.py results/habitat_tests_by_family.tsv.gz results/marker_intersections.tsv` |
| Counts quoted in the text (marker_text_counts.txt) | marker_text_counts.py | habitat_tests_by_family, habitat_marker_candidates, rp_real, neighbour calls; permutation runs with a second seed and with shrinkage | `python3 marker_text_counts.py results results/rp_benchmark/out/rp_seed18.tsv.gz results/rp_benchmark/out/rpash_real.tsv.gz` |
| Rows of the benchmark table and benchmark counts quoted in the text (rp_benchmark/benchmark_text.txt) | benchmark_text.py | rp_benchmark/sim_summary_by_setting.tsv, null_summary.tsv | seconds |
| Candidate table (habitat_marker_candidates.tsv.gz) | marker_candidates.py | habitat_tests_by_family, og_by_species, taxonomy, rp_real | `python3 marker_candidates.py results/habitat_tests_by_family.tsv.gz INPUT/og_by_species.tsv.gz INPUT/taxonomy_r232.tsv results/rp_real.tsv.gz none out.tsv.gz` |
| Fig. 1 (survey and family classes; overview/) | overview_tables.py, make_overview_figure.py | design.tsv, site_coordinates.tsv, og_by_species, og_annot, catalogue counts | `make summaries`, `make figures` |
| Fig. 3 (habitat markers; marker_figure_counts.tsv) | make_marker_figure.py | habitat_tests_by_family, habitat_marker_candidates, marker_intersections, site_resample_intervals, lineage_replication | `make figures` |
| Fig. 2 (species sorting) and Fig. 5 (evidence for unassigned families) | make_figures.py | q4_species_pref.tsv, bc_by_pairtype.json, hydro_by_genome.tsv, neighbour_calls_by_family | `make figures FIG_INPUT=<dir>` |
| Fig. 4 (gene neighbourhoods; loci_figure_consensus.tsv, loci_figure_arrangements.tsv) | make_loci_figure.py | loci_figure_families.tsv, loci_figure_names.tsv, loci_three_families_genes, shortlist/shortlist_loci_genes, loci_figure_occurrences | `make figures` |
| Supplementary table of individual loci (loci_figure_examples.tsv, loci_examples_table.tex) | loci_examples.py --families, loci_table_tex.py | gene tables, taxonomy, loci_figure_crosswalk_rows | `make summaries INPUT=<dir>` |
| Gene neighbourhoods of the three families (loci_three_families_genes.tsv.gz) | loci.py | master gene tables (cluster) | see the docstring of loci.py |
| Example loci and joint arrangements (loci_examples.tsv, loci_occurrences.tsv.gz, loci_combinations.tsv) | loci_examples.py | loci table, taxonomy, gene crosswalk rows | `make loci CROSSWALK=<file>` |
| Neighbour calls and their precision (neighbour_*.tsv) | neighbour_round2.py, neighbour_heldout.py, neighbours_by_lineage*.py | og_annot, og_neighbours, master gene tables | see docstrings |
| Sequence-dark checks (dark_family_member_search.tsv, dark_class/) | dark_members.py, dark_class_search.py | catalogue sequences, UniRef50 (cluster) | see docstrings |
| Annotation join and release classes | audit_join.py, audit_family_class.py, release_classes.py | master tables, crosswalk (cluster) | see docstrings |
| Batch checks (batch_*.tsv) | batch_checks.py, batch_marker_overlap.py | abundance matrix, design.tsv, laboratory batch records | see docstrings |
| Within-species comparisons (power_by_genome.tsv, power_alleles_*) | power_inject.py, power_alleles.py, spectrum_by_compartment.py | inStrain profiles (cluster) | `make mapping` |
| Hydrophilic proteins (Fig. 5c, d; Results) | hydrophilic_by_genome.py, hydrophilic_by_source.py, hydrophilic_within_lineage.py, composition_by_genome.py | protein shards, SPIRE genomes (cluster) | see docstrings |
| DNA repair families (Supplementary Note S3) | desert_traits_by_site.py, trait_genes_by_genome.py, ribosomal_proteins.py | microTrait and KOfam results (cluster) | see docstrings |
| Missed-homologue model (missed_homologue_*.tsv) | validate_missed_homologue.py, validate_missed_homologue_calibration.py, c_unknown_fast.py, stats_utils.py | per-gene pN/pS and UniRef50 hits (cluster) | see docstrings |
| Thermoplasmatota anchoring and sorting signals (thermo_localisation/) | sbatch_02_search.sh, 02_features.py, 03_combine.py | external-validation folder (cluster) | see thermo_localisation/README.txt |
| Exported-repertoire figure (fig_sorting_repertoire) | make_repertoire_figure.py | public package reproducibility/exported_repertoire_20261111 | `make figures REPRO_ROOT=...` |
| Predicted doubling time against completeness (sensitivity/growth_complete.tsv) | growth_complete.py | genome_traits.tsv, q4_species_pref.tsv | `python3 growth_complete.py INPUT/genome_traits.tsv INPUT/q4_species_pref.tsv out.tsv` |
| Neighbour categories against published mutant phenotypes (shortlist/fitness_agreement.tsv) | shortlist_fitness.py, shortlist_fitness_agreement.py | Fitness Browser database and proteins, neighbour calls | `python3 shortlist_fitness_agreement.py results/shortlist/fitness_best_hits.tsv.gz out.tsv` |
| Checks of tables and quoted numbers | checks.py, expected_numbers.tsv | results/ | `make checks` |

| Null calibration: habitat simulated at phylogenetic share 0.9 and 0.95, gene families simulated on the trees, 100 permutations of each test, pooled correction, co-occurrence groups (nulls/) | null_sim.py, gene_null_sim.py, perm_nulls.py, null_recounts.py, null_summaries.py, tree_calibration.py | six inputs | cluster; commands in the docstrings and in results/nulls/README.txt |
| Sensitivity of the markers: genomes passing the chimerism screen (all three tests), laboratory batch and thinning control, block sizes, log-ratio and stringent-mapping abundances, growth rate (sensitivity/) | sens_prefs.py, sens_compare.py, sens_support.py, sens_tree_markers_cov.py | six inputs, abundance matrix, design.tsv, batch records | cluster; results/sensitivity/README.txt |
| Comparison of the permutation test with the released R code (rp_validation/, robust_permutration_validation.txt) | rp_validation/ | six inputs, repermulize commit e97d179 | rp_validation/README.txt |
| Stable markers, literature status of the 40 unassigned ones, hydrogenase groups, plant-associated domains (shortlist/; Supplementary Table S5) | shortlist_*.py | candidate tables, og_by_species, og_annot, og_neighbours, master gene tables | results/shortlist/README.txt |
| Carriers and functions of the habitat markers (Table 2; marker_biology/) | marker_biology.py, marker_function_groups.py | habitat_marker_candidates, og_by_species, taxonomy | `python3 marker_biology.py results/habitat_marker_candidates.tsv.gz inputs/og_by_species.tsv.gz inputs/taxonomy_r232.tsv results/marker_biology` (about a minute, 2 GB); `python3 marker_function_groups.py results/habitat_marker_candidates.tsv.gz results/marker_biology/marker_function_groups.tsv` |
| Historical unused comparison with the GSPA function atlas v1: mapping of families to atlas families, agreement of neighbour categories with atlas statements, shortlist, Thermoplasmatota families (gspa/) | gspa_prepare_queries.py, gspa_best_hits.py, gspa_member_route.py, gspa_resolve.py, gspa_analyse.py, gspa_map.sbatch, gspa_analyse.sbatch | family representatives, atlas on the cluster, candidate and neighbour tables | cluster; `make atlas`, results/gspa/README.txt |
| Constraint of exported and internal Thermoplasmatota proteins, frequency spectrum, external cohorts, final selection of constrained sequence-dark genes (thermo_constraint/) | thermo_constraint/ | inStrain profiles (cluster), external export package | results/thermo_constraint/README.txt |

## What needs the cluster

Assembly, binning, gene calling, family clustering, database searches, read mapping and inStrain profiles are
products of the data paper. Within this folder, the site resampling (209 draws), the null and planted simulations,
the robust permutation test with 1,000 null phenotypes, the within-species power analyses, the member-level
UniRef50 search and the Thermoplasmatota searches ran on Shaheen III (Slurm, one 192-core node each, 1 to 8 hours).
`make cluster` prints their commands; the sbatch files take every path from environment variables. The default rebuild was also tested on a Shaheen compute node; none of the revision analyses ran on the laptop.

## Software

Python 3.11.9, numpy 2.4.6, pandas 3.0.6, scipy 1.17.1, matplotlib 3.11.2 and Biopython 1.88
were used on Shaheen III; `environment.yml` pins these versions. Seeds are fixed in the scripts (habitat_markers.py 7,
site halves 1, simulations as stated in null_sim.py and plant_sim.py). External tools and their versions are named
in the Methods of the manuscript.

## Revision evidence and scope

The primary soil pool contains 5,437 genomes; the catalogue has 5,438. The primary table contains
125,798 widespread families and 875 three-test markers, of which 154 have site support of at least 90%.
`results/generated/number_changes.tsv` records changes from the reviewed build. `results/effects/` supplies
within-taxonomic-family differences and 2,000-draw intervals. `results/sensitivity/revision_membership.tsv.gz`
is the complete primary-marker membership table for every sensitivity setting; its generated summaries
separate compartments and the transect. The 100 draws of blocks of 3, 6 and 10 sites are retained as summaries
and per-family supports. No unpublished atlas result is used in the active manuscript.

`make supporting-analyses` rebuilds the comparative composition, repair, within-species gene-power and
mutation summaries from the supplied per-genome/per-site inputs. The raw read mapping, 200-draw preference
uncertainty, robust permutations, simulation benchmark, neighbour inference and structure prediction are
retained upstream products. Recomputing those requires the resources in INPUTS.md and Slurm; the default
build verifies their reported derived counts and membership but does not remap reads or train protein models.
The immutable full-catalogue simulation and R-implementation benchmarks are explicitly distinguished from
the contaminant-excluded soil cohort. Archived manuscript versions and atlas tables are historical material.

A clean-output rebuild on Shaheen reproduced the exact screen/tree significance identities and numerical
statistics for every one of the 125,798 families. Ten regression tests cover missing identifiers, changed
missingness, changed significance with unchanged counts, repeated-site sampling, geographical weighting,
taxonomic fallback, contaminant identity and domain-label preservation. The complete analysis build also
checks the unclassified-family membership and the semantics of the generated sensitivity and shortlist tables.
The main and standalone supplementary PDFs are built in an isolated output directory to avoid stale BibTeX
files; the standalone supplement imports references to the main paper from its auxiliary file.

Publication tables are generated by `make publication-tables`. Hand edits to table bodies will be overwritten.
The environmental versions are pinned in environment.yml. `inputs/SHA256SUMS` is the authoritative checksum
inventory. Keep TMPDIR within a work directory, and submit all analysis targets to Slurm. Only text, git, brief
unit tests and LaTeX builds were executed on the local machine during this revision.

Primary significance calls use the tabulated adjusted P values (four significant digits), with a strict
threshold below 0.05. Raw console counts precede rounding: the screen logs 10,566 families, while the
reported table contains 10,564. Values rounding to exactly 0.05 are excluded. The mandatory comparison
checks the same persisted values and exact call identities, and the Methods state this numerical rule.

## Measured environmental axes, mutant-fitness ablation, external deserts and companion grouping

Four additional cluster analyses accompany the habitat-association suite, with scripts in
`environmental_axes/`, `fitness_ablation/`, `external_deserts/` and `companion_benchmark/` and compact
audited outputs in `results/environment/`, `results/fitness_ablation/`, `results/external_deserts/` and
`results/companion_benchmark/`. `make publication-tables` and `make checks` regenerate all five main-text
tables, all supplementary tables and every `\Result` macro directly from `results/` and verify all
expected scalars and SHA-256 table fingerprints. Large cluster inputs are documented in `INPUTS.md` and
their cluster entry points are printed by `make cluster`.
