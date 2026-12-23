# Northwest China comparison in Figure 4

Paired rhizosphere and bulk soils from Li et al. (2026), BioProject PRJNA1532915. Use Python 3.13 with NumPy, pandas, SciPy and Matplotlib. Run from this directory.

    python3 followup.py
    python3 species_test.py
    python3 species_permutation.py
    python3 species_sensitivity.py
    python3 clean_species.py
    python3 prediction.py
    python3 prediction.py rebuilt
    python3 macros.py
    python3 scope.py
    python3 controls.py
    python3 rebuild_diagnosis.py
    python3 phylo.py
    python3 macros.py
    python3 figure.py

plan.md and implementation.md are the analysis plan and implementation notes fixed before read mapping. primary.py is the planned analysis as run on the cluster from the per-library abundance tables and wrote contrasts.tsv and depth.tsv.gz. followup.py starts from the compact tables here, reproduces the planned rows of contrasts.tsv (asserted) and adds the descriptive breakdowns in followup.tsv: families by direction, matched families alone and two further restrictions of the carrier genomes.

* candidate_pairs.tsv: the 43 locations with one rhizosphere and one bulk library, with run accessions, host plant and aridity class (AR/AB arid, HR/HB hyper-arid).
* families.tsv: the 317 families with their Rub' al-Khali direction (positive favours roots, negative subsurface soil), carrier counts among the 1,701 genomes and the matched family.
* presence.tsv.gz: genome and family for every match at 50% identity and 80% coverage of both sequences.
* depth.tsv.gz: aligned bases divided by genome length for each library and genome, zero below 10% breadth.
* exclusions.tsv: for each genome, absence of a match at 95% average nucleotide identity to a Rub' al-Khali genome and presence of a genus name absent from the Rub' al-Khali catalogue.
* ani.tsv: all skani alignments between the two catalogues.
* eq_markers.tsv: test statistics and annotations of the 317 families from Supplementary Data 2.
* family_results.tsv: one row per family with annotations and mean differences (Supplementary Data 7). Differences are fractions of genome abundance in the predicted direction.
* followup.tsv and followup_summary.tsv: counts, means and sign-assignment probabilities behind Supplementary Table S22.

* genomes.tsv: completeness, contamination, length and published classification of the 1,701 genomes.
* mapping.tsv: primary and retained reads per library from the mapping logs.
* species_test.tsv, species_test_by_family.tsv, species_test_families.tsv and species_test_summary.tsv: the comparison among related species (Supplementary Table S23, Figure 4). species_test.py centres family presence and species preference within taxonomic families, and adjusts for completeness, contamination and log estimated genome size. Its sign assignment to one-degree cells tests consistency across locations.
* species_permutation.tsv, species_permutation_by_family.tsv: the same comparison with P values from permuting adjusted preferences among species within taxonomic groups (the P values reported in the paper).
* species_sensitivity.tsv: variants of the species comparison (lower panel of Supplementary Table S23).
* clean_build_counts.tsv, clean_build_distinct.tsv, clean_families.tsv, clean_presence.tsv.gz and clean_species_permutation*.tsv: the screen rebuilt in one pass with comparisons within laboratory batches and flagged genomes excluded, its 189 root versus subsurface markers with matched families, their matches in the 1,701 genomes and the comparison among related species (clean_species.py).
* prediction.tsv, prediction_species.tsv, prediction_families.tsv (and clean_ versions for the rebuilt screen): the number of root-associated minus subsurface-associated families that each species carries against its preference for the rhizosphere, and the correlation of family statistics between the deserts (prediction.py).
* taxonomy_r232.tsv: classification of the 1,701 genomes with GTDB-Tk v2.7.2 and release 232 of the Genome Taxonomy Database (classify_wf, default settings). eq_genera_r232.txt lists the genera of the Rub' al-Khali catalogue under the same release. The variants named r232 in species_sensitivity.tsv and prediction.tsv use this classification.
* scope_score.tsv, scope_components.tsv, scope_categories.tsv and scope_within_genera_by_family.tsv: the genome score by genus status and phylum, the detection and abundance components of preference, agreement by COG category and the families tested one by one within genera (scope.py; Supplementary Table S24).
* clean_original.tsv, clean_power.tsv and clean_diagnosis.tsv: the statistics of the 317 markers in the rebuilt screen, the sites, visits, libraries and genomes of both screens, and the summary (rebuild_diagnosis.py; with the path of the rebuilt screen's table it extracts the first two files again).
* controls.tsv and controls_pairs.tsv: each testable marker paired again with the testable matched family nearest in the number of Chinese carrier species, overall and within the same main carrier phylum, and one-to-one with every matched family used once (controls.py). Ties in the main phylum go to the first name in alphabetical order.
* china_bac120.tree and china_ar53.tree: FastTree trees of the 1,701 genomes from the GTDB-Tk v2.7.2 marker protein alignments (tree.sbatch). phylo.tsv and phylo_by_family.tsv: independent contrasts on these trees with Pagel's lambda (phylo.py, needs Biopython).
* SupplementaryData7.tsv: family_results.tsv joined with the species comparison, the comparison within genera (within_genus_*), the independent contrasts (tree_contrast_*) and the status in the rebuilt screen (rebuilt_screen_marker).

The split by direction of the association and the comparison among related species followed inspection of the planned results. Abundance refers to the published genomes of the Chinese survey.

The desc column keeps the eggNOG description as issued. For the family with Pfam domain DUF1529 it reads DUF1259.
