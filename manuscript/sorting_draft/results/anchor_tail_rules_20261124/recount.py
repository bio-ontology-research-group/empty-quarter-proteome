#!/usr/bin/env python3
"""Independent recount of the headline numbers of u_two_rules.py, with the csv module only (no shared code).
Prints: compared proteins, tail-rule and helix-rule positives, overlap, reference proteins and their recovery,
helices predicted in the reference proteins."""
import csv
import gzip
import os

here = os.path.dirname(os.path.abspath(__file__))
ours = os.path.join(here, "..", "..", "surface_screen", "results", "r3_anchored.tsv.gz")
his = ("/ibex/user/velazqal/eq_weekend_inputs/scratch/project/k10018/eq-protein-external-20261110/"
       "analysis3_localisation/results/eq_protein_evidence.tsv.gz")
tail = set()
with gzip.open(ours, "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["lineage"] == "Thermoplasmatota" and r["cterm_intact"] == "1":
            tail.add(r["protein"])
n = t = h = b = ref = rt = rh = ref_helix = 0
with gzip.open(his, "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["signalp_class"] == "OTHER" or r["c_complete"] != "True":
            continue
        n += 1
        it = r["gene_id"] in tail
        ih = r["tm_helices_mature"] == "1" and 0 <= int(r["cterm_tail_len"]) <= 30
        t += it
        h += ih
        b += it and ih
        s = r["cterm_sorting_signal_strict"]
        if "PGF" in s or "PEF" in s:
            ref += 1
            rt += it
            rh += ih
            ref_helix += int(r["tm_helices_total"]) > 0
print(f"compared {n}\ntail {t} ({100 * t / n:.2f} %)\nhelix {h} ({100 * h / n:.2f} %)\nboth {b}\n"
      f"reference {ref}\nreference called by tail {rt}\nreference called by helix {rh}\n"
      f"reference proteins with any predicted helix {ref_helix}")
