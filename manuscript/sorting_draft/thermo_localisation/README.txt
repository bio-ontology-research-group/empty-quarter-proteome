Copied on 24 Nov 2026 from empty-quarter/external-validation-20261110/analysis3_localisation (run on Shaheen, 10-11 Nov 2026).
sbatch_02_search.sh   HMMER 3.4 searches: TIGRFAM 15.0 / Pfam sorting-signal and sortase models against all proteins of the 237 genomes
02_features.py        per-protein features (SignalP, TMbed, C-terminal helix within 30 residues, sorting-signal hits)
03_combine.py         rules and summaries; rules.txt states them
archaeosortase_and_sorting_signals_per_genome.tsv   per genome: archaeosortase-family proteins (230 of 237 genomes with >= 1 strict hit)
Counts in the manuscript (from results/eq_protein_evidence.tsv.gz of that folder): 133,859 exported proteins (SignalP class
other than OTHER), 112,672 with a complete C-terminus; 5,860 with a single mature TMbed helix ending within 30 residues of
the C-terminus (cterm_tm1); 181 in 119 genomes with a C-terminal sorting-signal model hit (sorting_strict).
The 13.5% in the earlier draft could not be reproduced from these files and was replaced.
