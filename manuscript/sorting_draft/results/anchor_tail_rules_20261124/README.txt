Two rules for a C-terminal anchor tail in exported Thermoplasmatota proteins, compared protein by protein
Alejandra, 24 Nov 2026

Proteins: the 112,672 proteins of eq_protein_evidence.tsv.gz (analysis3_localisation) with c_eval = True
(SignalP class other than OTHER, complete C-terminus), 237 genomes.

FILES
  two_rules_proteins.tsv.gz   one row per protein (112,672)
      gene_id, genome_id      as in eq_protein_evidence.tsv.gz
      tailr                   True = tail rule (below)
      helix                   True = cterm_tm1 of eq_protein_evidence.tsv.gz
      ref                     True = cterm_sorting_signal_strict contains PGF or PEF (136 proteins)
      tm_helices_mature, cterm_tail_len   copied from eq_protein_evidence.tsv.gz
      rk10                    number of R or K in the final 10 residues
      aa_length, dark         copied from eq_protein_evidence.tsv.gz
  two_rules_summary.tsv       every number of the comparison (step, item, value)
  two_rules.py                script that made both files
  recount.py                  independent recount of the main numbers (csv module only)
  recount.txt                 its output

TAIL RULE
  Mature region: after the SignalP cleavage site (0-based start = cleavage position); after the first 30
  residues if SignalP gives no site.
  Kyte-Doolittle scale; other letters (X, U, B, Z) score 0.
  A protein of length L qualifies if some 18-residue window starting at s, with
      s >= max(L - 45, mature start)   and   s + 18 <= L,
  has a mean hydropathy >= 1.6, and the residues from max(s + 18, L - 10) to the end contain >= 2 R or K.
  The C-terminus must be complete (no partial flag at the 3' end).
  Exported in the original screen = SignalP SP, LIPO, TAT or TATLIPO (PILIN not counted). In that screen the rule
  called 18,829 of 139,142 exported proteins (13.5 %); 15,453 of them are among the 112,672 proteins here (13.7 %).

MAIN NUMBERS (two_rules_summary.tsv)
  tail rule 15,453; helix rule 5,860; both 4,144; tail only 11,309; helix only 1,716
  reference proteins 136: tail rule 110, helix rule 0; tm_helices_total = 0 in all 136
  >= 2 R/K in the final 10: reference 92 %; helix-only proteins 39 % (22 % have none)
  share of exported proteins called, genomes >= 70 % complete with / without archaeosortase A (TIGR04125 at its
  cutoff; 166 / 16 genomes): tail rule 13.3 % / 14.3 %; helix rule 5.1 % / 5.9 %

LIMITS
  The tail rule misses 26 of the 136 reference proteins (cause not examined). Neither rule depends on the presence
  of the enzyme. The reference is defined by existing models, which miss most of these tails.
  The scripts read files on IBEX; paths are at the top of each script.
