#!/usr/bin/env python3
"""Variable positions of the Thermoplasmatota population comparison (exported against internal genes).

Re-implementation, vectorised, of the classification in the analysis of 13 November 2026 (analyse_p2.py, kept
unchanged as analyse_p2_original.py in this folder). Input: one inStrain profile per site and visit (reads of all
samples of a site and visit pooled, mapped to the 237 Thermoplasmatota genomes; 159 of 217 site visits had a
profile) and the gene table of 01_gene_table.py.

A gene is callable in a site visit when it is complete (partial flag 00), at least 300 nt long, and covered at least
MINCOV-fold over at least MINB of its length; it is used when callable at >= MINSITES sites. A variant record of a
site visit is kept when the gene is callable there, the variant is protein-changing (N) or silent (S) and the
position is covered >= MINCOV-fold; it is a mixed position (P) when two or more alleles were called, and a fixed
alternative (A) when inStrain called a single non-reference base (class SNS). Every position is classed as
  shared         mixed at two or more sites,
  private_rare   mixed at one site only, largest minor-allele frequency there < 0.2,
  private_common mixed at one site only, largest minor-allele frequency >= 0.2,
  fixed          mixed nowhere, but the sites not mixed carry two or more versions (reference or a fixed base),
and dropped when every covered site carries the same non-reference base. The N/S type of a position is that of the
first site visit (in sorted order) in which it was recorded, as in the original script.

Outputs (OUT folder):
  positions.tsv.gz  gene, pos, mt, cat, n_poly_sites, n_poly_units, maf_max, maf_mean, codon (0-based codon index in
                    the gene), genome, exp, drk
  genes_used.tsv.gz gene, n_sites (sites at which callable), n_units

Command used (2 Dec 2026, lc-dell, 12 processes, 51 seconds):
  python3 02_positions.py --profiles <hypothesis-tests-20261112>/fable-pilots/p2/out/is_st \
      --genes ../results/thermo_constraint/gene_table.tsv.gz --out <work dir> [--min-sites 3 --min-cov 5 --min-breadth 0.8]
No random numbers are used.
"""
import argparse
import glob
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd


def read_unit(args):
    d, u, genes, mincov, minb = args
    gi = pd.read_csv(glob.glob(f"{d}/{u}/*_gene_info.tsv")[0], sep="\t",
                     usecols=["gene", "coverage", "breadth_minCov", "start", "end", "direction"])
    gi = gi[(gi.coverage >= mincov) & (gi.breadth_minCov >= minb) & gi.gene.isin(genes)]
    f = glob.glob(f"{d}/{u}/*_SNVs.tsv")
    sv = None
    if f and len(gi):
        sv = pd.read_csv(f[0], sep="\t", usecols=["position", "position_coverage", "allele_count", "con_base", "var_freq",
                                                  "gene", "mutation_type", "class"])
        sv = sv[sv.gene.isin(set(gi.gene)) & sv.mutation_type.isin(["N", "S"]) & (sv.position_coverage >= mincov)]
        sv = sv[(sv["class"] == "SNS") | (sv.allele_count >= 2)]
        sv = pd.DataFrame({"gene": sv.gene.values, "pos": sv.position.values,
                           "kind": np.where(sv["class"].values == "SNS", "A", "P"),
                           "base": sv.con_base.values, "freq": np.where(sv["class"].values == "SNS", 0.0, sv.var_freq.values),
                           "mt": sv.mutation_type.values, "unit": u})
    return u, gi[["gene", "start", "end", "direction"]].assign(unit=u), sv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--profiles", required=True, help="folder with one sub-folder per site visit (<site>_<trip>)")
    ap.add_argument("--genes", required=True, help="gene_table.tsv.gz from 01_gene_table.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-sites", type=int, default=3)
    ap.add_argument("--min-cov", type=float, default=5)
    ap.add_argument("--min-breadth", type=float, default=0.8)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    gc = pd.read_csv(a.genes, sep="\t", dtype={"partial": str})
    gc = gc[(gc.partial == "00") & (gc.length >= 300) & gc.exported.isin([True, False]) & gc.dark.isin([True, False])]
    gc = gc.set_index("gene")
    genes = set(gc.index)
    units = sorted(os.path.basename(p) for p in glob.glob(f"{a.profiles}/*")
                   if os.path.isdir(p) and glob.glob(p + "/*_gene_info.tsv"))
    order = {u: i for i, u in enumerate(units)}
    with ProcessPoolExecutor(a.threads) as ex:
        res = list(ex.map(read_unit, [(a.profiles, u, genes, a.min_cov, a.min_breadth) for u in units]))
    cal = pd.concat([r[1] for r in res], ignore_index=True)
    rec = pd.concat([r[2] for r in res if r[2] is not None and len(r[2])], ignore_index=True)
    cal["site"] = cal.unit.str.split("_").str[0]
    rec["site"] = rec.unit.str.split("_").str[0]
    nsite = cal.groupby("gene").site.nunique()
    ok = nsite[nsite >= a.min_sites].index
    print(f"units {len(units)}; genes well covered at >={a.min_sites} sites: {len(ok)} in {gc.loc[ok].genome.nunique()} genomes", flush=True)
    cal = cal[cal.gene.isin(ok)]
    rec = rec[rec.gene.isin(ok)].copy()
    rec["uo"] = rec.unit.map(order)
    # type of change: first unit in sorted order
    rec = rec.sort_values(["gene", "pos", "uo"])
    key = ["gene", "pos"]
    mt = rec.groupby(key, sort=False).mt.first()
    P = rec[rec.kind == "P"]
    A = rec[rec.kind == "A"]
    nps = P.groupby(key).site.nunique().rename("n_poly_sites")
    npu = P.groupby(key).size().rename("n_poly_units")
    maf_max = P.groupby(key).freq.max().rename("maf_max")
    maf_mean = P.groupby(key).freq.mean().rename("maf_mean")
    pos = pd.DataFrame({"mt": mt}).join([nps, npu, maf_max, maf_mean])
    pos[["n_poly_sites", "n_poly_units"]] = pos[["n_poly_sites", "n_poly_units"]].fillna(0).astype(int)
    # versions at sites without a mixed call
    psite = P[key + ["site"]].drop_duplicates().assign(isP=True)
    cu = cal.groupby(["gene", "site"]).size().rename("cu").reset_index()          # callable units per gene and site
    An = A.merge(psite, on=key + ["site"], how="left")
    An = An[An.isP.isna()]                                                        # A records at sites not mixed
    nb = An.groupby(key).base.nunique().rename("n_alt_bases")
    a_site = An.groupby(key + ["site"]).size().rename("nA").reset_index().merge(cu, on=["gene", "site"])
    a_site["ref_here"] = a_site.nA < a_site.cu                                    # some unit at the site has no record
    ref1 = a_site.groupby(key).ref_here.any().rename("ref_at_A_site")
    # sites with no record at all carry the reference: count sites with any record per position
    rs = rec[key + ["site"]].drop_duplicates().groupby(key).size().rename("n_rec_sites")
    pos = pos.join([nb, ref1, rs])
    pos["n_alt_bases"] = pos.n_alt_bases.fillna(0).astype(int)
    pos["ref_at_A_site"] = pos.ref_at_A_site.fillna(False).astype(bool)
    g_ns = nsite.reindex(pos.index.get_level_values(0)).to_numpy()
    ref_present = pos.ref_at_A_site.to_numpy() | (g_ns > pos.n_rec_sites.to_numpy())
    versions = pos.n_alt_bases.to_numpy() + ref_present.astype(int)
    cat = np.where(pos.n_poly_sites >= 2, "shared",
          np.where(pos.n_poly_sites == 1, np.where(pos.maf_max < 0.2, "private_rare", "private_common"),
          np.where(versions >= 2, "fixed", "refdiff")))
    pos["cat"] = cat
    pos = pos[pos.cat != "refdiff"].reset_index()
    # codon index within the gene (inStrain coordinates are 0-based and inclusive)
    co = cal.drop_duplicates("gene").set_index("gene")[["start", "end", "direction"]]
    c = co.reindex(pos.gene)
    off = np.where(c.direction.to_numpy() == 1, pos.pos.to_numpy() - c.start.to_numpy(), c.end.to_numpy() - pos.pos.to_numpy())
    pos["codon"] = off // 3
    pos = pos.join(gc[["genome", "exported", "dark"]].rename(columns={"exported": "exp", "dark": "drk"}), on="gene")
    cols = ["gene", "pos", "mt", "cat", "n_poly_sites", "n_poly_units", "maf_max", "maf_mean", "codon", "genome", "exp", "drk"]
    pos[cols].to_csv(f"{a.out}/positions.tsv.gz", sep="\t", index=False, float_format="%.4f")
    gu = pd.DataFrame({"n_sites": nsite.loc[ok], "n_units": cal.groupby("gene").size().loc[ok]})
    gu.index.name = "gene"
    gu.reset_index().to_csv(f"{a.out}/genes_used.tsv.gz", sep="\t", index=False)
    print("variable positions", len(pos), pos.groupby(["exp", "cat", "mt"]).size().to_string(), sep="\n")


if __name__ == "__main__":
    main()
