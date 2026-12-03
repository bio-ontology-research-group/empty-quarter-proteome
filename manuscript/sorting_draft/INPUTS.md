# Inputs of the scripts in sorting_draft/

The analyses of the paper start from derived tables of the Rub' al-Khali catalogue (species genomes, protein
families, abundance profiles), not from reads. This file lists every input file, where it comes from, its size and
checksum where the file was available when this list was made, and whether it is small enough to deposit with the
code. Paths of the original runs are given as `explore6/` (`hypothesis-tests-20261112/fable-pilots/explore6/` of
the analysis notes; on Shaheen III `/project/k10018/empty-quarter/hypothesis-tests-20261112-share/explore6-20261119/`)
and `catalog/` (the cross-genome catalogue of the data paper, `/project/k10018/empty-quarter/catalog/`).

## 1. The six inputs of the habitat tests (deposit: yes, 47.7 MB together)

`habitat_markers.py`, `tree_markers.py`, `robust_permutration.py`, `null_sim.py`, `plant_sim.py`,
`rp_plant_sim.py`, `perm_nulls.py`, `tree_calibration.py`, `marker_candidates.py` and `make tests` read these from one
folder (`INPUT`).

| File | Bytes | MD5 | SHA-256 | Content and origin |
|---|---:|---|---|---|
| og_by_species.tsv.gz | 42,470,020 | 99ce28369b1f5db684fa593b2ff61956 | 634e6e2a8f3b193f10da0662618f9851ec8c56510deb4a0944e5da63ed3f029e | protein family, sequence-dark flag, comma-separated carrier species genomes; the 542,805 families in at least five species. Written by `explore6/m1_master.py` from the MMseqs2 family clustering (`catalog/proteins/orthogroups/orthogroups_cluster.tsv`) and the UniRef50 screen of the representatives |
| q4_species_pref.tsv | 1,058,128 | 4c899c32f18f7167112ae1ad6abe19f9 | 2fa0944e4b4dd5528ed2aa9c489a62692757ef6f57c03504c1bf18d6508a25a0 | compartment preferences and transect position of the 5,438 species genomes (all sites and two site halves). `explore6/q4_pref.py` from the CoverM relative-abundance matrix and `design.tsv` (section 2); `site_resample.py` draw 0 reproduces it |
| genome_traits.tsv | 3,170,310 | 132d48a40a7d6805fb891d4bcd3d06a9 | 7aa7906c3c3a4c216c44ed790dfff54e1449cd0242336194685adfb1df239d6c | per species genome: size, GC, completeness and contamination (CheckM2), growth and taxonomy columns; catalogue genome table of the data paper |
| taxonomy_r232.tsv | 736,572 | 987cf3284b9e6b5d72745c4da5ce8427 | 7765d9cd55b80ae79d5e76ca71ee380963f08bf6b7072d971a6f72232791f1f6 | canonical GTDB R232 classification of the 5,438 genomes (GTDB-Tk v2.7.2); data paper |
| bac120.tree | 231,806 | f185d4094a9d73c3a79bfb99b86fd3d0 | 2d46d98916ace542d69f594d42bbb586b15ec19d6e71d075cbabc7b07cae187f | FastTree (LG+gamma) tree of the bacterial genomes from the GTDB-Tk bac120 marker alignment (`hypothesis-tests-20261112/proteome-fixes-20261123/tree/`), after `prune_duplicate_tips.py`: three archaeal genomes of sample 48PRr1 that also had a bac120 alignment (SemiBin_103, _112, _49) removed |
| ar53.tree | 28,054 | 80dc1c15e5be45d53de640551194473d | dbe30b89f5282d865aba18a1edb0c5657382b5d0ee27de2b8ef08cc4e4442db6 | the same for the archaeal genomes (ar53 alignment), with two bacterial genomes of sample 48PRr1 (SemiBin_129, _188) removed. Before 3 December 2026 both trees held all five genomes (bac120.tree 236,741 bytes, MD5 e93b8313c27380897c2ebaef1f0d6f11; ar53.tree 28,714 bytes, MD5 abadc38a540b7ee1e34d14d5dc965a7c), which entered the tree tests twice |

## 2. Further small inputs (deposit: yes)

| File | Bytes | MD5 | Used by | Content and origin |
|---|---:|---|---|---|
| og_annot.tsv.gz | 35,873,230 | 99fadd3892e3ab38315303a327633ff1 | overview_tables.py, neighbour_heldout.py, neighbour_round2.py, shortlist_table.py | family-level annotation (most frequent eggNOG annotation of the joined members), `explore6/m2_context.py`. **Its header labels are shifted**: the columns are family, dark, n_genera, COG category, KEGG orthologue, Pfam, description, description (the header says og, dark, n_genera, eggnog_og, cog, ko, pfam, desc); the scripts rename them |
| og_neighbours.tsv.gz | 40,753,274 | 25414627b34fdf00d900e698749346e2 | neighbour_heldout.py, neighbour_round2.py, shortlist_table.py | families within three genes of each family and the genera in which each neighbour recurs; `explore6/m2_context.py` |
| design.tsv | 922,247 | 0dfa9d1247e588aa8be0d16165d8868b | overview_tables.py, site_resample.py, sens_prefs.py | one row per profiled shotgun sample (site, visit, compartment, inclusion flag, transect km, batch columns); abundance rebuild of the ecology analysis (`hypothesis-tests-20261112/fable-pilots/results/`). The 546 rows with `included` true and a soil compartment are the core set |
| sample_by_mag_coverm_relative_abundance.npz | 4,097,175 | dcefd1c1dfb32c24adfc13914a391413 | site_resample.py, sens_prefs.py, species_pref_se.py, q4_pref.py | CoverM v0.7.0 relative abundance of the 5,438 genomes in the profiled libraries (sparse matrix; ecology analysis, `fable-pilots/results/`) |
| mag_index.tsv | 259,990 | a8a2edd5ba124c3c7a900416800c4cb9 | the same | column order of the abundance matrix |
| site_coordinates.tsv | 3,807 | ab203e2e5e572b0a0c2d4c2ad6733133 | overview_tables.py | latitude, longitude and transect position of the 60 sites; data paper (`hypothesis-tests-20261112/ecology/inputs/`) |
| bc_by_pairtype.json | 44,941 | a23d484012127946751d7f12524dd87f | make_figures.py | Bray-Curtis dissimilarities by pair type; `explore6/q4_pref.py` |
| hydro_by_genome.tsv | 935,989 | b6bd53149a6ac06b20443a25076ce766 | make_figures.py | hydrophilic, glycine-rich proteins per genome for the Rub' al-Khali and SPIRE genome sets; `hydrophilic_by_genome.py` on the protein shards |
| catalogue_counts.tsv (in results/overview/) | 38 | ef9667b4c2c4198167b1371304d004e7 | overview_tables.py | number of families (6,043,585 lines of `catalog/proteins/orthogroups/og_recurrence.tsv`) and of sequence-dark families (419,748 rows of `catalog/dark_matter/families/darkfamily_to_mag.tsv`); the command is in `overview_tables.py` |

## 3. Inputs that stay on the cluster (deposit: no, or only through the data paper)

| Input | Size | Used by | Origin |
|---|---|---|---|
| master gene tables (one per sample, `explore/master/*.tsv.gz`) | ~20 GB | loci.py, neighbours_by_lineage.py, shortlist_loci.py | `explore6/m1_master.py`: Pyrodigal genes of the species genomes joined to Bakta and eggNOG annotations. The run folder on Shaheen scratch was removed; `results/loci_three_families_genes.tsv.gz` is the saved output of loci.py |
| catalog/proteins/orthogroups (cluster table, sequences) | ~23 GB | dark_members.py, audit_join.py | MMseqs2 family clustering of the data paper |
| UniRef50 release 2026_01 MMseqs2 database | ~70 GB | dark_class_search.py and the member search | UniProt |
| gene-level crosswalk (`catalog/gene-crosswalk-20261123/`) | ~2 GB | loci_examples.py (rows of the example contigs, optional), release_classes.py | data paper |
| gene_counts.tsv.gz, uniref_best.tsv.gz of the gene-statistics package | ~1 GB | c_unknown_fast.py, validate_missed_homologue*.py | per-gene pN/pS (inStrain) and best UniRef50 hit per gene (`fable-pilots/agy/pkg3_genestats/`) |
| inStrain profiles per library, read-mapping views | ~TB | power_inject.py, power_alleles.py, spectrum_by_compartment.py | data and ecology papers |
| protein shards, KOfam profiles | ~60 GB | hydrophilic_by_genome.py, composition_by_genome.py, ribosomal_proteins.py, trait_genes_by_genome.py | catalogue proteins; KOfam (KEGG) |
| external-validation folder (harmonised genomes, SignalP 6, TMbed, Pfam/TIGRFAM/dbCAN/MEROPS) | ~50 GB | thermo_localisation/*.py | `external-validation-20261110/` on Shaheen; database files are arguments of 03_combine.py |
| microTrait matrices, KEGG repair counts, WorldClim layers | ~1 GB | desert_traits_by_site.py | `hypothesis-tests-20261112/desert-comparison-20261122/` |
| laboratory batch records (`library_batches.tsv`) | <1 MB | batch_checks.py | master sample sheet (`master-sheet-20261124/derived/`) |
| exported-repertoire result tables | ~10 MB | make_repertoire_figure.py | public package `reproducibility/exported_repertoire_20261111/` |

## 4. Intermediate tables kept in results/

Every table in `results/` is described in `results/README.txt`. The figures and `checks.py` read only these and the
files of section 2, so `make figures` and `make checks` run without the cluster.
