#!/usr/bin/env python3
"""Tail rule (ours, surface_screen R3) against helix rule (Robert, analysis3_localisation), protein by protein.

Design in ../README.md (section of 2026-11-24). Writes ../results/u_two_rules.tsv (all numbers, long format) and
../results/u_two_rules_proteins.tsv.gz (one row per compared protein).
"""
import gzip
import os
import numpy as np
import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
res = os.path.join(here, "..", "results")
OURS = os.path.join(here, "..", "..", "surface_screen", "results", "r3_anchored.tsv.gz")
HIS = ("/ibex/user/velazqal/eq_weekend_inputs/scratch/project/k10018/eq-protein-external-20261110/"
       "analysis3_localisation/results/eq_protein_evidence.tsv.gz")
PROT = "/ibex/scratch/projects/c2014/rob/metagenomics/06_darkmatter/drep_rep_proteomes"
ENZ = os.path.join(res, "g_enzymes_desert.tsv")
TAX = "/ibex/user/velazqal/eq_weekend_inputs/explore6/taxonomy.tsv"

h = pd.read_csv(HIS, sep="\t", low_memory=False)
o = pd.read_csv(OURS, sep="\t")
o = o[o.lineage == "Thermoplasmatota"]
o["gene_id"] = o.protein
out = []
out.append(("input", "his table: proteins", len(h)))
out.append(("input", "his table: exported (SignalP not OTHER)", int(h.sp_pos.sum())))
out.append(("input", "his table: exported with complete C-terminus", int(h.c_eval.sum())))
out.append(("input", "his helix rule positive (cterm_tm1)", int(h.cterm_tm1.sum())))
out.append(("input", "our table: tail rule positive, exported", len(o)))
out.append(("input", "our table: tail rule positive, C-terminus intact", int((o.cterm_intact == 1).sum())))
out.append(("input", "our tail-positive proteins present in his table", int(o.gene_id.isin(h.gene_id).sum())))
out.append(("input", "our tail-positive proteins that his table calls exported", int(o.gene_id.isin(h.gene_id[h.sp_pos]).sum())))

# compared set: exported and C-complete in his table; ours restricted to cterm_intact
x = h[h.c_eval].copy()
tail_ids = set(o.gene_id[o.cterm_intact == 1])
x["tailr"] = x.gene_id.isin(tail_ids)
x["helix"] = x.cterm_tm1.astype(bool)
x["ref"] = x.cterm_sorting_signal_strict.fillna("").str.contains("PGF|PEF")
out.append(("compared", "proteins (exported, complete C-terminus, his table)", len(x)))
out.append(("compared", "tail rule positive", int(x.tailr.sum())))
out.append(("compared", "helix rule positive", int(x.helix.sum())))

# final-10 R/K for every compared protein, from the sequences
rk = {}
need = set(x.gene_id)
for g in sorted(x.genome_id.unique()):
    with gzip.open(f"{PROT}/{g}.faa.gz", "rt") as fh:
        pid, seq = None, []
        def flush():
            if pid is not None:
                s = "".join(seq).rstrip("*")
                k = pid if "::" in pid else f"{g}::{pid}"
                if k in need:
                    rk[k] = sum(c in "RK" for c in s[-10:])
        for line in fh:
            if line[0] == ">":
                flush()
                pid, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
        flush()
x["rk10"] = x.gene_id.map(rk)
out.append(("compared", "proteins with a sequence found", int(x.rk10.notna().sum())))

# 1 overlap
both = x.tailr & x.helix
to = x.tailr & ~x.helix
ho = ~x.tailr & x.helix
out += [("1 overlap", "both rules", int(both.sum())), ("1 overlap", "tail rule only", int(to.sum())),
        ("1 overlap", "helix rule only", int(ho.sum())),
        ("1 overlap", "share of helix-rule proteins also called by the tail rule", round(both.sum() / x.helix.sum(), 4)),
        ("1 overlap", "share of tail-rule proteins also called by the helix rule", round(both.sum() / x.tailr.sum(), 4))]

# 2 recovery of the reference
r = x[x.ref]
out += [("2 reference", "reference proteins (PGF/PEF model hit at the C-terminus)", len(r)),
        ("2 reference", "called by the tail rule", int(r.tailr.sum())),
        ("2 reference", "called by the helix rule", int(r.helix.sum())),
        ("2 reference", "called by both", int((r.tailr & r.helix).sum())),
        ("2 reference", "called by neither", int((~r.tailr & ~r.helix).sum()))]

# 3 what the reference looks like
out += [("3 reference shape", "mature helices = 0 / 1 / >=2",
         f"{int((r.tm_helices_mature == 0).sum())} / {int((r.tm_helices_mature == 1).sum())} / {int((r.tm_helices_mature >= 2).sum())}"),
        ("3 reference shape", "R/K in final 10: share with >= 2", round((r.rk10 >= 2).mean(), 4)),
        ("3 reference shape", "R/K in final 10: median", float(r.rk10.median()))]
rt = r[r.cterm_tail_len >= 0].cterm_tail_len
lo, hi = np.percentile(rt, [5, 95]) if len(rt) else (np.nan, np.nan)
out += [("3 reference shape", "residues after the last helix: n with a helix", len(rt)),
        ("3 reference shape", "residues after the last helix: 5 % / median / 95 %", f"{lo:.0f} / {rt.median():.0f} / {hi:.0f}")]

# 4 resemblance
def describe(name, m):
    y = x[m]
    hh = y[y.cterm_tail_len >= 0]
    return [("4 resemblance", f"{name}: proteins", len(y)),
            ("4 resemblance", f"{name}: share with >= 2 mature helices", round((y.tm_helices_mature >= 2).mean(), 4)),
            ("4 resemblance", f"{name}: share with 0 mature helices", round((y.tm_helices_mature == 0).mean(), 4)),
            ("4 resemblance", f"{name}: share with >= 2 R/K in final 10", round((y.rk10 >= 2).mean(), 4)),
            ("4 resemblance", f"{name}: share with 0 R/K in final 10", round((y.rk10 == 0).mean(), 4)),
            ("4 resemblance", f"{name}: share whose last helix ends within the reference range", round(((y.cterm_tail_len >= lo) & (y.cterm_tail_len <= hi)).mean(), 4)),
            ("4 resemblance", f"{name}: share that is a reference protein", round(y.ref.mean(), 4))]
for name, m in [("both rules", both), ("tail rule only", to), ("helix rule only", ho), ("neither rule", ~x.tailr & ~x.helix),
                ("reference", x.ref)]:
    out += describe(name, m)

# 5 dependence on archaeosortase A
enz = pd.read_csv(ENZ, sep="\t")
withA = set(enz.genome[enz.best_typed_model == "TIGR04125"])
tax = pd.read_csv(TAX, sep="\t")
gcol = "genome" if "genome" in tax.columns else tax.columns[0]
tax = tax.set_index(gcol)
tax["order"] = tax.canonical_gtdb_r232_classification.str.extract(r"o__([^;]*)")[0]
ocol = ["order"]
ccol = [c for c in tax.columns if "completeness" in c.lower()]
pg = x.groupby("genome_id").agg(n=("gene_id", "size"), tail=("tailr", "sum"), helix=("helix", "sum"), both=("tailr", lambda s: 0)).reset_index()
pg["both"] = x[both].groupby("genome_id").size().reindex(pg.genome_id).fillna(0).values
pg["A"] = pg.genome_id.isin(withA)
pg["order"] = pg.genome_id.map(tax[ocol[0]]) if ocol else "all"
pg["comp"] = pg.genome_id.map(tax[ccol[0]]) if ccol else 100.0
out.append(("5 enzyme", "genomes with archaeosortase A (best typed model TIGR04125) / all", f"{int(pg.A.sum())} / {len(pg)}"))
q = pg[pg.comp >= 70]
out.append(("5 enzyme", "genomes >= 70 % complete: with / without archaeosortase A", f"{int(q.A.sum())} / {int((~q.A).sum())}"))
for rule in ["tail", "helix", "both"]:
    a = q[q.A]; b = q[~q.A]
    out.append(("5 enzyme", f"{rule}: pooled share of exported proteins, with / without the enzyme",
                f"{100 * a[rule].sum() / a.n.sum():.2f} % / {100 * b[rule].sum() / b.n.sum():.2f} %"))
    rows = []
    for od, z in q.groupby("order"):
        if z.A.sum() >= 3 and (~z.A).sum() >= 3:
            rows.append((od, z[z.A][rule].sum() / z[z.A].n.sum(), z[~z.A][rule].sum() / z[~z.A].n.sum(), int(z.A.sum()), int((~z.A).sum())))
    for od, pa, pb, na, nb in rows:
        out.append(("5 enzyme", f"{rule}: order {od} ({na} with, {nb} without)", f"{100 * pa:.2f} % / {100 * pb:.2f} % (ratio {pa / pb:.2f})"))

pd.DataFrame(out, columns=["step", "item", "value"]).to_csv(os.path.join(res, "u_two_rules.tsv"), sep="\t", index=False)
x[["gene_id", "genome_id", "tailr", "helix", "ref", "tm_helices_mature", "cterm_tail_len", "rk10", "aa_length", "dark"]].to_csv(
    os.path.join(res, "u_two_rules_proteins.tsv.gz"), sep="\t", index=False)
for s, i, v in out:
    print(f"{s}\t{i}\t{v}")
