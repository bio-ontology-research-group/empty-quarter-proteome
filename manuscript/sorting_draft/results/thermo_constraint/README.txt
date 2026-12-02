Thermoplasmatota constraint and export checks, 2 December 2026 (scripts in ../../thermo_constraint/)

Provenance of the published comparison (exported against internal genes, 58,991 genes in 99 species)
  Original scripts as run 12-13 Nov 2026: ../../thermo_constraint/original_20261113/ (README.txt there).
  Software (log/log.log of all 217 site-visit inStrain profiles; conda history of the mapping environment):
  inStrain 1.11.0, samtools 1.16.1, Bowtie2 2.5.4. The 297-species bacterial run (549 per-sample profiles) used the
  same environment (inStrain 1.11.0 in all 549 logs). The variant-level table of the 5-fold run had been overwritten
  by the 10-fold run; positions.tsv.gz rebuilds it from the profiles and reproduces every count and interval.

Files
  gene_table.tsv.gz        all 772,550 genes of the 237 genomes: a3 gene table + signal-peptide codons and their
                           silent/protein-changing site counts (S_sp, N_sp) and mature-protein counts (S_mat, N_mat)
                           (01_gene_table.py)
  genes_used.tsv.gz        the 58,991 genes callable (>=5-fold over >=80% of length) at >=3 sites (02_positions.py)
  positions.tsv.gz         2,170,037 variable positions: N/S type, class (private_rare, private_common, shared, fixed),
                           number of sites and site visits where mixed, largest and mean minor-allele frequency,
                           codon index in the gene (02_positions.py; 20 MB)
  constraint_report.txt    full output of 03_constraint_stats.py (Shaheen job 16385335)
  constraint_results.tsv   the same as a table: analysis, category, counts, N/S of internal and focal genes, ratio and
                           2.5/97.5 percentiles of 2,000 genome draws (seed 7), silent-density ratio
                           analyses: whole_gene, mature, mature_matched, mature_dark, class_<SignalP class>_{mature,whole},
                           quality_*, blocks_{family,order}_*, leave_out_<order>_*, only_<order>_mature,
                           spectrum_maf, spectrum_sites, gene_quantile_ratio_*, trimmed_top_genes,
                           gene_intermediate_excess
  constraint_gene_level.tsv.gz  per gene (mature protein, polymorphic positions): N, S, N/S sites, rare and
                           common-or-shared counts, gene-level pN/pS (+0.5), genome-centred log ratio
  export_or_blocks.tsv     export odds ratios recomputed from the per-genome strata of
                           reproducibility/external_export_20261110 (exact replay of the published genus-block
                           intervals) with family- and order-block intervals and crude frequencies (export_or_blocks.py)
  missed_homologue_thermoplasmatota_final_selection.tsv  ../missed_homologue_thermoplasmatota_model_unexplained_genes.tsv
                           with columns is_long (length >= 600 nt), is_constrained (eb_pNpS <= genome_mean_pNpS),
                           is_unexplained (prob_detection_failure < 0.2) and final_selection (all three); 2,135 True
  final_selection_report.txt  counts behind the final selection (final_selection.py)
