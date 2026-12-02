Scripts of the Thermoplasmatota population comparison as run on Shaheen III, 12-13 November 2026
(work folder eq-hyp-fable-20261112, archived as /project/k10018/empty-quarter/analyses/eq-hyp-fable-20261112/).
Only the hard-coded cluster paths were replaced by environment variables (W, EXT, EQ_DATA, MAPPING_ENV, P2_DIR);
the commands are otherwise unchanged.

Order and Slurm jobs:
  s0_ref.sbatch / s0_ref.py   reference of the 237 desert Thermoplasmatota genomes (thermo237_genomes.txt; s0_ref.py
                              expects <W>/code/thermo237.txt with genome id and FASTA path), contig-to-genome table,
                              genes.fna in inStrain format; bowtie2-build
  s1_map.sbatch               Bowtie2 of every site sample to the reference (job 15970924, array 0-68)
  a1_merge_profile.sbatch     samtools merge of the samples of each site and visit; inStrain profile per site visit
                              (--min_mapq 2 --skip_mm_profiling --min_genome_coverage 2)
  a3_gene_table.sbatch / .py  gene table: SignalP 6.0h class and cleavage site, UniRef50 2026_01 dark flag, Nei-Gojobori
                              silent and protein-changing site counts (job 15973933)
  analyse_p2.py               the published statistics (run locally on 13 Nov 2026; output p2_result_cov5_sites3.txt,
                              `python3 analyse_p2.py 3 5 0.8` with P2_DIR holding out/is_st and out/gene_classes.tsv)
Software actually used (log/log.log of all 217 site-visit profiles and the conda history of the environment):
  inStrain 1.11.0, samtools 1.16.1, Bowtie2 2.5.4 (environment /project/k10018/sw/envs/mapping, created 28 Oct 2026,
  unchanged since), Python 3.11.9, numpy 2.4.6, pandas 3.0.6, scipy 1.17.1.
The vectorised re-implementation in ../02_positions.py and ../03_constraint_stats.py reproduces every count and
interval of analyse_p2.py from the same profiles.
