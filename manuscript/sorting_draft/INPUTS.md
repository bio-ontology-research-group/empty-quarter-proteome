# Inputs and rebuild boundary

The default `make` starts with derived catalogue, phenotype, per-genome and per-site tables. It does not
remap raw reads or predict every protein structure. Every file below is shipped in `inputs/`; `SHA256SUMS`
is the authoritative inventory of exact bytes. Verify it from that directory with `sha256sum -c SHA256SUMS`.
The statistical environment is pinned in `environment.yml`.

## Habitat and resampling inputs

| Input | Meaning | Origin |
|---|---|---|
| `og_by_species.tsv.gz` | 542,805 families in at least five species, with carrier lists | MMseqs2 catalogue clustering and representative UniRef50 search |
| `q4_species_pref.tsv` | Four preferences and site-half estimates | CoverM abundance, paired sample design and transect positions; primary phenotypes exclude the flagged contaminant |
| `genome_traits.tsv` | Completeness, contamination, genome size, growth and taxonomy | Data-paper genome resource and gRodon predictions |
| `taxonomy_r232.tsv` | Classification of the 5,438 catalogue genomes | GTDB-Tk 2.7.2, release 232 |
| `bac120.tree`, `ar53.tree` | Domain-specific species trees | FastTree LG+gamma on GTDB marker alignments, with five duplicate cross-domain placements pruned |
| `sample_by_mag_coverm_relative_abundance.npz`, `mag_index.tsv` | Sparse sample-by-genome abundance and column identities | CoverM 0.7.0; ecology abundance resource |
| `design.tsv`, `site_coordinates.tsv` | Samples, inclusion, compartments, campaigns, coordinates | Fixed data/ecology specimen design; 546 mapped transect libraries |
| `library_batches.tsv` | Extraction kit, library kit and sequencing run | Specimen ledger and sequencing manifests |
| `excluded_genomes.txt` | Laboratory-contaminant exclusion | Data-paper flag for V42PRr2__single_SemiBin_33 |
| `gunc_pg3_not_pass.txt`, `excl_pass90.txt`, `excl_no_dt.txt` | Quality/completeness and missing-growth masks | GUNC/proGenomes 3, CheckM2 and gRodon records |

The geographical sensitivity uses positive abundance weights; CLR values are exponentiated before weighting.
The contaminant is removed before normalisation. Root-only and equal-visit variants retain explicit detection
and eligibility rules. Stringent mapping sensitivity requires the data-paper refined mapping tables (the
revision used the 181 MB coverage table and 157 MB reference table on Shaheen); these raw derived tables are
outside the default build. The complete reported membership masks and per-run summaries are shipped.

## Annotation, composition and supporting analyses

| Input | Meaning | Origin |
|---|---|---|
| `og_annot.tsv.gz` | Family COG, KEGG, Pfam and product consensus | Coordinate join of catalogue predictions to bin Bakta/eggNOG annotations; header labels are shifted, and readers explicitly relabel them |
| `og_neighbours.tsv.gz` | Neighbour-family recurrence by genus | Catalogue master gene tables, ±3 genes |
| `og_composition.tsv.gz` | Protein composition by family and class | Catalogue protein shards |
| `catalogue_counts.tsv` | Total and sequence-dark family counts | 6,043,585 families, including 419,748 sequence-dark families |
| `bc_by_pairtype.json` | Pairwise dissimilarity distributions | Ecological abundance analysis |
| `hydro_by_genome.tsv` | Figure distributions of hydrophilic proteins | Catalogue and SPIRE protein sets |
| `composition_by_genome.tsv` | Comparative composition, taxonomy, study and genome covariates | Catalogue plus SPIRE v1; the scripts apply the exclusion and ≥500-protein threshold |
| `repair_genome_sites.tsv` | Source, site and coordinates of repair genome collection | External-desert and SPIRE assembly intake |
| `repair_genome_counts.tsv` | Repair families, ribosomal controls, phylum, assembly length and site | The original repair/microTrait records; reconstruction reproduces every baseline site mean before applying the contaminant exclusion |
| `population_gene_power.tsv` | Gene-coverage tests and injected-effect power by genome/contrast | Primary read-profile experiment; retained input includes the flagged genome, which the summary excludes |
| `mutation_profile_summary.tsv.gz` | Rare-variant totals by sample and genome | Read-level spectrum extraction from inStrain profiles |
| `mutation_site_level.tsv` | Paired mutation metrics by genome and site | Coverage-matched rare-variant calls, with repeated visits averaged |
| `mutation_spectrum.tsv.gz` | Six substitution classes and callable opportunities | The same read-level spectrum experiment |

The original master tables were recovered from the institutional proteome audit archive on Shaheen, not
regenerated from a new gene caller. The shortlist's extracted gene rows, all example-locus crosswalk rows,
annotation audits, topology sequence and predictions, effect estimates and provenance receipts are retained
under `results/`. `results/generated/` contains the exact publication table bodies and number-change receipt.

## Upstream resources outside the default rebuild

Raw reads and per-library inStrain profiles, catalogue protein/cluster files, UniRef50 2026_01, the full release
crosswalk, KOfam profiles, external localisation databases and complete structure models remain institutional
resources. Access and eventual public deposits are governed by the data paper and the manuscript's release
todos. Historical institutional fetching is documented in `../../reproducibility/large_inputs.json` and the
repository's fetch script. No public deposit was made in this revision.

The three-test phenotype permutations, site/block resampling, simulation benchmarks, neighbour holdouts and
sequence/structure searches are retained upstream outputs with scripts. The active build recomputes their
reported counts, joins and completeness checks; `make cluster` prints upstream Slurm entry points. The
full-catalogue simulation and R-implementation benchmarks use 5,438 genomes; observed soil analyses exclude
the flagged genome. Historical atlas tables and archived manuscripts are not active evidence.

## Preference precision and catalogue metadata

The primary phenotype table stores four significant digits. Sensitivity exports use six;
reconstruction can therefore add boundary calls even when the correlation rounds to 1.0000.
The baseline reconstruction retains all 1,313 primary two-test families and adds one family
(DS: 263 to 264). Primary calls always use the shipped four-digit phenotype and tabulated
four-digit adjusted P values. Every split phenotype is masked for the excluded genome.
Carrier counts and representative identifiers describe the 5,438-genome catalogue; the
5,437-genome soil cohort defines association eligibility. `second_pass_summary.py` records
which catalogue carrier counts include the excluded genome.

The archived anchoring helpers accept `ANCHOR_EVIDENCE`, `ANCHOR_PROTEOMES`,
`ANCHOR_TAXONOMY`, `ANCHOR_TAILS`, `ANCHOR_ENZYMES` and `ANCHOR_OUTPUT` environment
paths. Each input used by a helper and the output directory are required explicitly; there are no host-specific defaults.


The allele-power index is reconstructed from the population view's archived
`gene_classes.tsv`: complete calls (`partial == 00`) of at least 300 nucleotides,
then the same sorted genome grouping used by the original sign-flip producer.
`allele_genome_index.tsv` records all 297 index-to-genome assignments and eligible
gene counts. `allele_power_all_catalogue.tsv` preserves the original 225 rows.
`allele_summary.py` joins the identities, removes the flagged genome's one
comparison (5,505 positions), and resamples the 115 remaining species 2,000 times
(seed 3). The published cohort has 224 comparisons and 16,561,133 positions.
The raw read-mapping tests are unchanged; the cohort summary and bootstrap are
recomputed from their saved per-comparison sufficient statistics.

## Measured environmental axes, mutant-fitness ablation, external deserts and companion grouping

Compact audited outputs for four additional cluster analyses are shipped under `results/environment/`,
`results/fitness_ablation/`, `results/external_deserts/` and `results/companion_benchmark/`, and their
scripts live in `environmental_axes/`, `fitness_ablation/`, `external_deserts/` and `companion_benchmark/`.
Their large upstream inputs remain on Shaheen III (read-only cluster copies) and are outside the default
local rebuild:

| Analysis | Large cluster input | Origin / location |
|---|---|---|
| Environmental axes | `ph_accepted_measurements.tsv`, `environmental_measurements_curated.tsv`, `climate_site_summary.tsv`, `predicted_ogt.tsv` | Data-paper environmental metadata and companion thermal-prior OGT predictions (Shaheen III `/project/k10018/` and companion packages) |
| Mutant-fitness ablation | `feba.db.gz`, `tested_fitness.tsv.gz`, `analysis_rows.tsv.gz` | Fitness Browser SQLite release (`/project/k10018/sw/db/fitness-browser-20261205/feba.db.gz`) |
| External desert audits | Northwest China 98 BioSample XMLs and 1,871 assemblies (`PRJNA1532915`, 1,701 published MAGs); Qaidam Basin 1,773 MAGs (`10.5281/zenodo.15743210`) and MMseqs2 hit table (`hits.tsv.gz`) | Public desert genome archives staged on Shaheen III (`/scratch/project/k10018/work/extensions-20261205/shared/`) |
| Conditional grouping benchmark | Full-catalogue gene-cluster table (`orthogroups_cluster.tsv`), genome-wide proximity graph (`physical_operon_edges.tsv.gz`), and 90-case simulation archive (`case_evidence.tar`) | Institutional catalogue (`/project/k10018/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_cluster.tsv`) and cluster benchmark outputs |

`checks.py` verifies row widths, identifier columns and raw-to-summary consistency across all shipped
tables, and `publish_tables.py`, `publish_remaining_tables.py` and `manuscript_numbers.py` regenerate
all main-text and supplementary LaTeX table bodies and `\Result` macros directly from `results/`.
