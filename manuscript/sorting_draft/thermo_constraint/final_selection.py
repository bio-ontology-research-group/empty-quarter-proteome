#!/usr/bin/env python3
"""Adds an explicit final-selection flag to the table of long, constrained sequence-dark Thermoplasmatota genes
(results/missed_homologue_thermoplasmatota_model_unexplained_genes.tsv, 2,443 rows) and checks the counts quoted
in the manuscript.

Final selection (manuscript, Results on Thermoplasmatota): length >= 600 nt (column length), at least as constrained
as the average gene of the genome (eb_pNpS <= genome_mean_pNpS; eb_pNpS is the gene's ratio of protein-changing to
silent variants shrunk towards the genome mean), and probability below 0.2 that a homologue of this length and rate
of change would be missed (prob_detection_failure < 0.2). The input table also holds 308 genes whose shrunk ratio
exceeds the genome mean; they are flagged final_selection = False.

Command used (2 Dec 2026):
  python3 final_selection.py ../results/missed_homologue_thermoplasmatota_model_unexplained_genes.tsv \
      ../results/missed_homologue_validation_thermoplasmatota.tsv \
      ../results/thermo_constraint/missed_homologue_thermoplasmatota_final_selection.tsv
"""
import sys

import pandas as pd

src, val, out = sys.argv[1:4]
d = pd.read_csv(src, sep="\t")
d["is_long"] = d.length >= 600
d["is_constrained"] = d.eb_pNpS <= d.genome_mean_pNpS
d["is_unexplained"] = d.prob_detection_failure < 0.2
d["final_selection"] = d.is_long & d.is_constrained & d.is_unexplained
s = d[d.final_selection]
print(f"rows {len(d)} in {d.genome.nunique()} genomes; final selection {len(s)} genes in {s.genome.nunique()} genomes; "
      f"exported {int(s.exported.sum())} ({100 * s.exported.mean():.1f}%)")
print("rows failing each criterion:", {k: int((~d[k]).sum()) for k in ["is_long", "is_constrained", "is_unexplained"]})
print("signal-peptide classes of the final selection:", s.sp_class.value_counts().to_dict())
v = pd.read_csv(val, sep="\t")
r = v.iloc[0]
lc = r.thermo_long_constrained + r.thermo_dark_long_constrained
print(f"sequence-dark genes (model input): {int(r.thermo_dark)}; long and constrained among them: {int(r.thermo_dark_long_constrained)}; "
      f"long and constrained genes with a match: {int(r.thermo_long_constrained)}")
print(f"share of the selected genes among all long, constrained genes: {100 * len(s) / lc:.1f}% "
      f"(={len(s)}/({int(r.thermo_long_constrained)}+{int(r.thermo_dark_long_constrained)}))")
print(f"long, constrained genes with a match whose best score lies between the threshold and 70 bits: {100 * r.thermo_long_constrained_obs_share:.1f}%")
d.to_csv(out, sep="\t", index=False)
