#!/usr/bin/env python3
"""Export odds ratios of the harmonised Thermoplasmatota comparison, recomputed from the per-genome
strata sums, with resampling blocks of genus (as published), family and order.

Input: the per-genome tables written by reproducibility/external_export_20261110/code/export_comparison.py
(per_genome_all_genes.tsv, per_genome_complete_interior.tsv). Each row carries, for one genome, the
Mantel-Haenszel numerator R = sum a*d/n and denominator S = sum b*c/n over its seven length classes
(a = sequence-dark with signal peptide, b = dark without, c = matched with, d = matched without), so
the Mantel-Haenszel odds ratio of a cohort is sum R / sum S.

Step 1 replays the published run (same seed, same order of cohorts and subsets, genus blocks) and
checks that point estimates and intervals agree with export_by_cohort.tsv.
Step 2 repeats the bootstrap with blocks of family and of order. A genome without a named family
(order) falls back to its genus block, so that unnamed lineages are not pooled into one block.
Crude frequencies (share of dark and of matched genes with a signal peptide, and their ratio) are
reported next to the adjusted odds ratio.

Command used (2 Dec 2026):
  python3 export_or_blocks.py \
     --pkg <public package>/reproducibility/external_export_20261110/results \
     --out ../results/thermo_constraint
Seeds: 20261110 for the replay (as published); 7 for the family/order bootstraps. 2,000 draws.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

SHORT = ["eq", "external247", "maeke35", "smag354", "spire1084"]
UNNAMED = {"", "g__", "f__", "o__", "missing", "none", "nan"}


def boot(pg, block, rng, draws):
    codes, _ = pd.factorize(pg[block])
    k = codes.max() + 1
    cols = ["R", "S", "n_genes", "n_dark", "n_sp", "n_dark_sp"]
    sums = np.zeros((k, len(cols)))
    np.add.at(sums, codes, pg[cols].to_numpy(float))
    res = np.empty((draws, 4))
    for i in range(draws):
        s = sums[rng.integers(0, k, k)].sum(axis=0)
        R, S, n, nd, nsp, ndsp = s
        res[i] = [np.log(R / S), nd / n, ndsp / nd, (nsp - ndsp) / (n - nd)]
    return res, k


def q(x):
    return np.percentile(x, [2.5, 97.5])


def subsets(pg, eq_orders):
    return {"all": pg.index == pg.index,
            "quality_70_5": ((pg.comp >= 70) & (pg.cont <= 5)).to_numpy(),
            "eq_named_orders": pg.tax_order.isin(eq_orders).to_numpy()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pkg", type=Path, required=True, help="results folder of external_export_20261110")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--draws", type=int, default=2000)
    a = ap.parse_args()
    pub = pd.read_csv(a.pkg / "export_by_cohort.tsv", sep="\t")
    tabs = {gs: pd.read_csv(a.pkg / f"per_genome_{gs}.tsv", sep="\t", dtype={"tax_order": str, "tax_family": str, "tax_genus": str})
            for gs in ["all_genes", "complete_interior"]}
    eq_orders = set(tabs["all_genes"].loc[tabs["all_genes"].cohort_short == "eq", "tax_order"]) - UNNAMED
    # ---- step 1: replay
    rng = np.random.default_rng(20261110)
    rows = []
    for gs, pg in tabs.items():
        pg["pooled_external"] = pg.cohort_short != "eq"
        for sname, mask in subsets(pg, eq_orders).items():
            sub = pg[mask]
            groups = {c: sub[sub.cohort_short == c] for c in SHORT}
            groups["pooled_external"] = sub[sub.pooled_external]
            for cname, part in groups.items():
                if len(part) < 5 or part.S.sum() == 0:
                    continue
                b, k = boot(part, "block", rng, a.draws)
                lo, hi = np.exp(q(b[:, 0]))
                n, nd, nsp, ndsp = (part[c].sum() for c in ["n_genes", "n_dark", "n_sp", "n_dark_sp"])
                rows.append({"gene_set": gs, "subset": sname, "cohort": cname, "n_genomes": len(part),
                             "mh_or": part.R.sum() / part.S.sum(), "ci_low_genus": lo, "ci_high_genus": hi,
                             "n_blocks_genus": k, "sp_in_dark": ndsp / nd, "sp_in_matched": (nsp - ndsp) / (n - nd),
                             "crude_ratio": (ndsp / nd) / ((nsp - ndsp) / (n - nd)),
                             "crude_odds_ratio": (ndsp / (nd - ndsp)) / ((nsp - ndsp) / ((n - nd) - (nsp - ndsp)))})
    res = pd.DataFrame(rows)
    chk = res.merge(pub[["gene_set", "subset", "cohort", "mh_or", "mh_or_ci_low", "mh_or_ci_high"]],
                    on=["gene_set", "subset", "cohort"], suffixes=("", "_pub"))
    dev = np.max(np.abs(np.r_[chk.mh_or - chk.mh_or_pub, chk.ci_low_genus - chk.mh_or_ci_low, chk.ci_high_genus - chk.mh_or_ci_high]))
    print(f"replay: {len(chk)} rows compared with export_by_cohort.tsv; largest absolute difference {dev:.2e}")
    # ---- step 2: family and order blocks
    rng = np.random.default_rng(7)
    extra = []
    for gs, pg in tabs.items():
        for lev in ["tax_family", "tax_order"]:
            v = pg[lev].fillna("").astype(str)
            pg["blk_" + lev] = np.where(v.isin(UNNAMED), pg.block, v)
        for sname, mask in subsets(pg, eq_orders).items():
            sub = pg[mask]
            groups = {c: sub[sub.cohort_short == c] for c in SHORT}
            groups["pooled_external"] = sub[sub.pooled_external]
            for cname, part in groups.items():
                if len(part) < 5 or part.S.sum() == 0:
                    continue
                r = {"gene_set": gs, "subset": sname, "cohort": cname}
                for lev, tag in [("blk_tax_family", "family"), ("blk_tax_order", "order")]:
                    b, k = boot(part, lev, rng, a.draws)
                    lo, hi = np.exp(q(b[:, 0]))
                    r.update({f"ci_low_{tag}": lo, f"ci_high_{tag}": hi, f"n_blocks_{tag}": k})
                extra.append(r)
    res = res.merge(pd.DataFrame(extra), on=["gene_set", "subset", "cohort"])
    a.out.mkdir(parents=True, exist_ok=True)
    res.to_csv(a.out / "export_or_blocks.tsv", sep="\t", index=False, float_format="%.4f")
    pd.set_option("display.width", 250)
    print(res[res.gene_set == "all_genes"].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
