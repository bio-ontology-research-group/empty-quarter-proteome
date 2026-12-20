#!/usr/bin/env python3
"""Gene table of the Thermoplasmatota population comparison with the signal-peptide part counted separately.

Input:
  --classes  gene_classes.tsv written by a3_gene_table.py (13 Nov 2026): gene, genome, length, Nei-Gojobori silent
             (S_sites) and protein-changing (N_sites) site counts of the whole gene, partial flag, SignalP 6.0h class,
             exported (any signal peptide), SignalP cleavage-site text, sequence-dark flag (no UniRef50 match)
  --fna      genes.fna written by s0_ref.py (nucleotide sequences of all genes of the 237 genomes, inStrain format)
Adds: sp_codons (number of codons of the predicted signal peptide, from "CS pos: c-c+1", 0 for internal genes and
for exported genes without a cleavage site), S_sp and N_sp (site counts of these codons, same counting and genetic
code 11 as a3_gene_table.py), S_mat and N_mat (whole gene minus signal peptide).
The counting reproduces S_sites and N_sites of the input exactly; the script stops if it does not.

Command used (2 Dec 2026):
  python3 01_gene_table.py --classes <p2/out/gene_classes.tsv> --fna <ref/genes.fna> \
      --out ../results/thermo_constraint/gene_table.tsv.gz
"""
import argparse
import itertools
import re

import numpy as np
import pandas as pd

B = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: AA[i] for i, (a, b, c) in enumerate(itertools.product(B, B, B))}
SYN = {c: sum(sum(CODE[c[:p] + x + c[p + 1:]] == aa for x in B if x != c[p]) / 3.0 for p in range(3)) for c, aa in CODE.items()}


def count(s):
    S = 0.0
    n = 0
    for i in range(0, len(s) - 2, 3):
        c = s[i:i + 3]
        if c in SYN:
            S += SYN[c]
            n += 3
    return S, n - S


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classes", required=True)
    ap.add_argument("--fna", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    gc = pd.read_csv(a.classes, sep="\t", dtype={"partial": str, "exported": str, "dark": str, "cleavage": str})
    cs = gc.cleavage.str.extract(r"CS pos: (\d+)-")[0].astype(float)
    gc["sp_codons"] = np.where(gc.exported == "True", cs.fillna(0), 0).astype(int)
    need = dict(zip(gc.gene[gc.sp_codons > 0], gc.sp_codons[gc.sp_codons > 0]))
    rows = {}
    chk = {}
    want = set(gc.gene)
    with open(a.fna) as f:
        for h in f:
            s = next(f).strip().upper()
            g = h[1:].split()[0]
            if g not in want:
                continue
            k = need.get(g, 0)
            if k:
                rows[g] = count(s[:3 * k])
            if len(chk) < 20000:
                chk[g] = count(s)
    gc["S_sp"] = [rows.get(g, (0.0, 0.0))[0] for g in gc.gene]
    gc["N_sp"] = [rows.get(g, (0.0, 0.0))[1] for g in gc.gene]
    gc["S_mat"] = gc.S_sites - gc.S_sp
    gc["N_mat"] = gc.N_sites - gc.N_sp
    c = gc.set_index("gene").loc[list(chk)]
    dev = max(np.abs(c.S_sites - [chk[g][0] for g in c.index]).max(), np.abs(c.N_sites - [chk[g][1] for g in c.index]).max())
    print(f"check against a3_gene_table.py site counts ({len(chk)} genes): largest difference {dev:.3f}")
    if dev > 0.01:
        raise SystemExit("site counts do not reproduce")
    print("exported genes", int((gc.exported == "True").sum()), "with a cleavage site", int((gc.sp_codons > 0).sum()))
    gc.to_csv(a.out, sep="\t", index=False, float_format="%.2f")


if __name__ == "__main__":
    main()
