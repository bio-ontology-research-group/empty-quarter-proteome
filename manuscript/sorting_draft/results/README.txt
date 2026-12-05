Current primary soil results exclude the data-paper laboratory contaminant. Catalogue resource summaries and
explicitly labelled historical simulations retain the full catalogue. See ../README.md and ../INPUTS.md for the
rebuild boundary and source provenance. Results generated during the December review are:
  effects/             within-family differences and 95% intervals for 986 associations and functional groups
  generated/           publication table bodies, sensitivity counts, checked values and old/new receipt
  sensitivity/revision_* complete marker membership and block/campaign/batch/mapping comparisons
  composition/         source-study and lineage resampling with the soil exclusion
  repair/              baseline reconstruction and contaminant-excluded per-site comparisons
  mutation/            contaminant-excluded mutation counts, paired metrics and six-class comparisons
  population_gene_summary.tsv   gene-coverage power and inferred differentiated share over 65 species
  topology/            DUF7990 sequence and direct TMbed prediction
  literature/          DOI resolution audit; four companion identifiers remain pending
  tests/               regenerated primary screen/tree statistics compared strictly against published tables

Historical and unchanged source-table descriptions follow:
habitat_tests_by_family.tsv.gz    one row per protein family present in at least 20 species: t and q of the screen
                                  (t_RS ... q_km), within genera (_genus), on genomes passing the chimerism screen
                                  (_pass), on the tree (_tree); stability over lineages (stab_); habitat marker flags
                                  (screen and tree, same variable and direction); support over resampled sites
                                  (site_ and block_ columns: share of draws); annotation class
marker_intersections.tsv          overlap of the screen with the other analyses, per habitat variable
neighbour_calls_by_family.tsv.gz  category called from gene neighbours (pcat), weight (f), agreement (share)
neighbour_precision_by_category.tsv
power_by_genome.tsv               within-species comparison of gene coverage: observed, random-sign and injected rates
loci_consensus.tsv                most frequent domain architecture at each position around the three example families
                                  (written by ../make_loci_figure.py; the values drawn in the loci figure)
missed_homologue_validation.tsv   check of the missed-homologue model with a raised search threshold
RS root-adjacent against surface, RD root-adjacent against subsurface, DS subsurface against surface, km transect position.
null_summary.tsv                  families returned by the screen, the tree test and both, per simulation of a habitat
                                  variable that follows the tree (lam = share of phylogenetic variance) and is unrelated to genes
power_alleles_by_comparison.tsv   within-species comparison of allele frequencies: observed, random-sign and injected rates
dark_family_member_search.tsv     member-level database search of sequence-dark families (share of members with a match)
planted_simulation_summary.tsv    as null_summary.tsv, with 30, 100 or 300 families given a known effect on the simulated
                                  habitat; per simulation, variable and rule: families returned, planted families among
                                  them, other families, power by effect size (sorting_draft/plant_sim.py)

Added 24 November 2026 (round 5)
robust_permutration_validation.txt  check of the Python reimplementation of the robust permutration test (Tran, Kananen and
                                  Bradley 2026; ../robust_permutration.py) against the released R code (repermulize, ashr)
rp_real.tsv.gz, rpash_real.tsv.gz robust permutration test on the observed preferences: per family and habitat variable t, p, q
                                  and number of null preferences used (early stopping); rpash with adaptive shrinkage first
                                  (compartment contrasts only); *_info.tsv: species, tip extension, families tested and significant
rp_sim_summary.tsv, rp_sim_by_simulation.tsv.gz
                                  benchmark on the planted-signal simulations (../rp_plant_sim.py, ../rp_sim_summary.py):
                                  families returned, planted among them (purity) and planted recovered, per rule: screen, tree,
                                  both (the two-test rule), rp and rpash alone, and each intersected with the screen (_screen)
                                  or with both tests (_both); nplant 0 = no planted families
habitat_marker_candidates.tsv.gz  the 1,313 two-test candidates, one row per family and habitat variable: direction, screen,
                                  within-genus and tree statistics, q values, support over resampled sites and site blocks,
                                  carriers (species, genera, families, phyla, main phylum), annotation, robust permutration t and q
neighbour_heldout_summary.tsv, neighbour_heldout_splits.tsv, neighbour_heldout_precision_by_category.tsv, neighbour_heldout.log
                                  held-out evaluation of the neighbour rules with thresholds chosen on a training part, by family
                                  (neighbourhood groups), by lineage (halves of the phyla) and both (../neighbour_heldout.py)
loci_examples.tsv                 five real loci of the three example families with release locus tags (../loci_examples.py)
loci_occurrences.tsv.gz           every occurrence of the three families: genome, phylum, contig, focal gene, coordinates and
                                  number of consensus positions matched
loci_three_families_genes.tsv.gz  every gene within five positions of every occurrence (output of ../loci.py); 18 columns,
                                  the last (desc) the eggNOG description; its header was repaired by adding 'desc' (the
                                  former 17-name header shifted every column when read)
loci_combinations.tsv             occurrences in which the main neighbours occur together
batch_preferences_batch.tsv       compartment preferences within one laboratory batch and with batch in the model, against the
                                  published preferences (../batch_checks.py)
batch_variance_visit_batch.tsv    variance of log abundance explained by visit and by batch within site, per compartment
batch_pairs_bray_curtis_summary.tsv  Bray-Curtis dissimilarity of sample pairs by pair type and shared batch factor
batch_marker_overlap.tsv          markers from within-batch preferences against the published markers (../batch_marker_overlap.py)
missed_homologue_calibration.tsv  calibration of the missed-homologue model: ten bins of predicted probability that a match falls
                                  below a raised threshold, mean predicted and observed share, for bacterial genes (set bacteria,
                                  model fitted on 366 bacterial genomes) and Thermoplasmatota genes (model fitted on 99
                                  Thermoplasmatota genomes with their own UniRef50 2026_01 search; ../validate_missed_homologue_calibration.py)
missed_homologue_validation_thermoplasmatota.tsv  as missed_homologue_validation.tsv, for the Thermoplasmatota genes
missed_homologue_thermoplasmatota_model_unexplained_genes.tsv  long, constrained sequence-dark genes under the model fitted on
                                  Thermoplasmatota genes

Figure and check tables (rebuilt by `make summaries` and `make figures`)
loci_figure_families.tsv          families of the loci figure (panel, family, label, joint arrangements counted); since the
                                  revision DUF4212, DUF7990 and the family without a known domain
loci_figure_names.tsv             labels drawn for each Pfam architecture in the loci figure
loci_figure_consensus.tsv         the values drawn in the loci figure (../make_loci_figure.py); loci_consensus.tsv keeps the
                                  values of the first version (DUF4212, DUF485, DUF2271)
loci_figure_arrangements.tsv      joint arrangements written under each row of the loci figure (../make_loci_figure.py)
loci_figure_occurrences.tsv.gz, loci_figure_examples.tsv, loci_figure_combinations.tsv, loci_figure_examples.log
                                  as loci_occurrences / loci_examples / loci_combinations, for the families of the figure
                                  (../loci_examples.py --families; genes from loci_three_families_genes.tsv.gz and
                                  shortlist/shortlist_loci_genes.tsv.gz)
loci_figure_crosswalk_rows.tsv.gz rows of the gene-level crosswalk of the data paper for the example genes (release locus tag
                                  and Bakta product); extracted on Shaheen from catalog/gene-crosswalk-20261123/crosswalk/
loci_examples_shortlist.tsv       example loci of DUF7990 and the family without a known domain (subset of loci_figure_examples.tsv)
loci_examples_table.tex           LaTeX body of the supplementary table of individual loci (../loci_table_tex.py)
site_resample_summary.txt         printed summary of the 209 site-resampling draws (../site_resample_collect.py on Shaheen)
site_resample_intervals.tsv       from it: per variable and rule (screen, tree, both), the count with all sites and the 2.5th
                                  percentile, median and 97.5th percentile over 100 draws of sites and of blocks of six sites
screen_splits.log                 printed output of ../habitat_markers.py with --perm 1 --splits 30 (replication of direction
                                  between two random halves of the taxonomic families)
lineage_replication.tsv           from it: per variable, median number of strong associations and the share with the same sign
                                  in the other half (mean and range over 30 divisions), and with the same sign and |t| > 2
marker_figure_counts.tsv          every count shown in the habitat-marker figure (../make_marker_figure.py)
overview/                         input tables of the overview figure (../overview_tables.py): sites.tsv (59 transect sites:
                                  coordinates, transect km, summed great-circle distance, samples and visits per compartment),
                                  compartments.tsv (samples, sites, visits per compartment of the 546 core samples),
                                  family_classes.tsv (families per class: all, in >= 5 and in >= 20 species),
                                  catalogue_counts.tsv (families and sequence-dark families of the catalogue)
tests/                            (only after `make tests`) screen and tree test rerun from the six inputs
gspa/                             comparison with the GSPA function atlas v1 (release 27 November 2026); see gspa/README.txt
marker_biology/                   main carrier lineages of the habitat markers per taxonomic rank, functional categories and named functions by habitat direction (../marker_biology.py, ../marker_function_groups.py; Table 2)

Added 3 December 2026
marker_text_counts.txt            counts quoted in the text that no other script prints (../marker_text_counts.py)
