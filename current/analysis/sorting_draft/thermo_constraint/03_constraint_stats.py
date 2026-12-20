#!/usr/bin/env python3
"""Constraint on exported against internal genes of Thermoplasmatota populations: published comparison, mature
proteins, signal-peptide classes, genome quality, lineage resampling, frequency spectrum and gene-level spread.

Inputs (written by 01_gene_table.py and 02_positions.py):
  --genes      gene_table.tsv.gz     per gene: genome, exported, dark, sp_class, sp_codons, N/S sites (whole, mature)
  --positions  positions.tsv.gz      per variable position: gene, mt (N/S), cat, maf_max, maf_mean, n_poly_sites, codon
  --used       genes_used.tsv.gz     genes callable at >= 3 sites (58,991)
  --taxonomy   taxonomy_r232.tsv     genome, checkm_completeness, contamination, GTDB r232 classification
  --gunc       gunc_progenomes3.tsv  genome, gunc_status
Definitions as in the analysis of 13 November 2026 (analyse_p2.py): N/S = (protein-changing variants per
protein-changing site) / (silent variants per silent site), summed over the genes of a class; the exported/internal
ratio compares exported with internal genes of the same genomes; intervals resample genomes (species) with
replacement. Part A replays the published bootstrap exactly (numpy default_rng(1), 500 draws, the published order
of draws; point = median of draws, as published). All new analyses use default_rng(7) and 2,000 draws and report
the point estimate from the data with the 2.5 and 97.5 percentiles of the draws.

Mature proteins: variable positions in the codons of the predicted signal peptide (codon index < SignalP cleavage
position) are removed and the sites of these codons are subtracted (exported genes only).

Command used (2 Dec 2026, Shaheen III job 16385335 through run_stats.sbatch, about 2 minutes):
  python3 03_constraint_stats.py --genes ../results/thermo_constraint/gene_table.tsv.gz \
     --positions <work>/positions.tsv.gz --used <work>/genes_used.tsv.gz \
     --taxonomy <explore6>/taxonomy_r232.tsv --gunc <explore6>/markers2/gunc_progenomes3.tsv \
     --out ../results/thermo_constraint > ../results/thermo_constraint/constraint_report.txt
"""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

CATS = ["private_rare", "private_common", "shared", "fixed"]


# ---------------------------------------------------------------- aggregation helpers
def arrays(V, G, gen, key, Ncol="N_sites", Scol="S_sites", cats=CATS, catcol="cat"):
    """per genome arrays: cnt[g, cls(0 internal,1 focal), cat, N/S] and st[g, cls, N/S sites]"""
    gi = {g: i for i, g in enumerate(gen)}
    cnt = np.zeros((len(gen), 2, len(cats), 2))
    st = np.zeros((len(gen), 2, 2))
    v = V[V[catcol].isin(cats)]
    t = v.groupby(["genome", key, catcol, "mt"]).size()
    for (g, e, c, m), n in t.items():
        if g in gi:
            cnt[gi[g], int(e), cats.index(c), 0 if m == "N" else 1] += n
    s = G.groupby(["genome", key])[[Ncol, Scol]].sum()
    for (g, e), r in s.iterrows():
        if g in gi:
            st[gi[g], int(e)] = r.values
    return cnt, st


def nsr(cnt, st):
    c = cnt.sum(0)
    s = st.sum(0)
    with np.errstate(all="ignore"):
        w = (c[:, :, 0] / s[:, None, 0]) / (c[:, :, 1] / s[:, None, 1])
        ds = 1000 * c[:, :, 1] / s[:, None, 1]
    return w, ds


def boot_arrays(cnt, st, idx_list):
    out_r, out_s, out_w = [], [], []
    for idx in idx_list:
        w, ds = nsr(cnt[idx], st[idx])
        with np.errstate(all="ignore"):
            out_r.append(w[1] / w[0])
            out_s.append(ds[1] / ds[0])
        out_w.append(w)
    return np.array(out_r), np.array(out_s), np.array(out_w)


def fmt(p, lo, hi):
    return f"{p:.2f} ({lo:.2f}-{hi:.2f})"


def pct(x):
    return np.nanpercentile(x, 2.5, axis=0), np.nanpercentile(x, 97.5, axis=0)


def compare(V, G, key, rng, B=2000, Ncol="N_sites", Scol="S_sites", blocks=None, cats=CATS, catcol="cat"):
    """exported(focal)/internal N/S ratio per category, point + interval. blocks: genome -> block label."""
    gen = sorted(G.genome.unique())
    cnt, st = arrays(V, G, gen, key, Ncol, Scol, cats, catcol)
    w, ds = nsr(cnt, st)
    with np.errstate(all="ignore"):
        pr, ps = w[1] / w[0], ds[1] / ds[0]
    if blocks is None:
        idx = [rng.integers(0, len(gen), len(gen)) for _ in range(B)]
    else:
        lab = np.array([blocks[g] for g in gen])
        u = np.unique(lab)
        members = [np.flatnonzero(lab == x) for x in u]
        idx = []
        for _ in range(B):
            pick = rng.integers(0, len(u), len(u))
            idx.append(np.concatenate([members[k] for k in pick]))
    r, s, _ = boot_arrays(cnt, st, idx)
    lo, hi = pct(r)
    slo, shi = pct(s)
    c = cnt.sum(0)
    return dict(n_genomes=len(gen), n_genes=len(G), n_focal=int(G[key].sum()), ratio=pr, lo=lo, hi=hi,
                silent=ps, slo=slo, shi=shi, w=w, counts=c)


def rows_of(label, res, cats=CATS):
    out = []
    for i, c in enumerate(cats):
        out.append(dict(analysis=label, category=c, n_genomes=res["n_genomes"], n_genes=res["n_genes"],
                        n_focal_genes=res["n_focal"], N_focal=int(res["counts"][1, i, 0]), S_focal=int(res["counts"][1, i, 1]),
                        N_internal=int(res["counts"][0, i, 0]), S_internal=int(res["counts"][0, i, 1]),
                        NS_internal=res["w"][0, i], NS_focal=res["w"][1, i],
                        ratio=res["ratio"][i], ci_low=res["lo"][i], ci_high=res["hi"][i],
                        silent_density_ratio=res["silent"][i], silent_ci_low=res["slo"][i], silent_ci_high=res["shi"][i]))
    return out


def show(label, res, cats=CATS):
    print(f"\n--- {label}: genomes {res['n_genomes']}, genes {res['n_genes']} (focal {res['n_focal']})")
    for i, c in enumerate(cats):
        print(f"  {c:16s} N/S internal {res['w'][0, i]:.3f}  focal {res['w'][1, i]:.3f}  ratio {fmt(res['ratio'][i], res['lo'][i], res['hi'][i])}"
              f"  silent density ratio {fmt(res['silent'][i], res['slo'][i], res['shi'][i])}")


# ---------------------------------------------------------------- part A: published replay
def replay(V, G):
    """exact replay of analyse_p2.py boot(): rng default_rng(1), 500 draws, rng.choice(genomes) per draw,
    three successive reports (all genes, matched, dark)."""
    rng = np.random.default_rng(1)
    out = {}
    for lab, vv, gg in [("all", V, G), ("matched", V[~V.drk], G[~G.drk]), ("dark", V[V.drk], G[G.drk])]:
        gen = np.array(sorted(gg.genome.unique()))
        cnt, st = arrays(vv, gg, list(gen), "exp")
        pos = {g: i for i, g in enumerate(gen)}
        r, fx, sh, sd = [], [], [], []
        for b in range(500):
            pick = rng.choice(gen, len(gen))
            idx = np.array([pos[g] for g in pick])
            c = cnt[idx].sum(0)
            s = st[idx].sum(0)
            w = (c[:, :, 0] / s[:, None, 0]) / (c[:, :, 1] / s[:, None, 1])
            d = c[:, :, 1] / s[:, None, 1]
            r.append(w[1] / w[0])
            sd.append(d[1] / d[0])
            n = c[:, 0:2, 0].sum(1)
            ss = c[:, 0:2, 1].sum(1)
            fx.append((c[:, 3, 0] / c[:, 3, 1]) / (n / ss))
            sh.append((c[:, 2, 0] / c[:, 2, 1]) / (n / ss))
        out[lab] = tuple(np.array(x) for x in (r, sd, fx, sh))
    return out


def med(x):
    return f"{np.median(x):.2f} ({np.percentile(x, 2.5):.2f} to {np.percentile(x, 97.5):.2f})"


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True)
    ap.add_argument("--positions", required=True)
    ap.add_argument("--used", required=True)
    ap.add_argument("--taxonomy", required=True)
    ap.add_argument("--gunc", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--draws", type=int, default=2000)
    a = ap.parse_args()
    gt = pd.read_csv(a.genes, sep="\t", dtype={"partial": str, "exported": str, "dark": str})
    used = pd.read_csv(a.used, sep="\t")
    G = gt[gt.gene.isin(used.gene)].copy()
    G["exp"] = G.exported == "True"
    G["drk"] = G.dark == "True"
    V = pd.read_csv(a.positions, sep="\t")
    V = V.merge(G[["gene", "sp_codons", "sp_class"]], on="gene", how="left")
    V["in_sp"] = V.codon < V.sp_codons
    print(f"genes {len(G)} (exported {int(G.exp.sum())}) in {G.genome.nunique()} genomes; variable positions {len(V)}")

    # A. replay
    print("\n=== A. Published comparison (replay of analyse_p2.py: bootstrap median and 2.5-97.5 percentiles, 500 draws, seed 1)")
    rp = replay(V, G)
    for lab in ["all", "matched", "dark"]:
        r, sd, fx, sh = rp[lab]
        print(f"  {lab}:")
        for i, c in enumerate(CATS):
            print(f"    exported/internal N/S, {c:14s}: {med(r[:, i])}   silent density ratio: {med(sd[:, i])}")
        print(f"    internal: fixed/private {med(fx[:, 0])}; shared/private {med(sh[:, 0])}")
        print(f"    exported: fixed/private {med(fx[:, 1])}; shared/private {med(sh[:, 1])}")
    w = nsr(*arrays(V, G, sorted(G.genome.unique()), "exp"))[0]
    wd = nsr(*arrays(V[V.drk], G[G.drk], sorted(G[G.drk].genome.unique()), "exp"))[0]
    wm = nsr(*arrays(V[~V.drk], G[~G.drk], sorted(G[~G.drk].genome.unique()), "exp"))[0]
    print(f"  rare-variant N/S: internal dark {wd[0, 0]:.3f}, exported matched {wm[1, 0]:.3f}, internal matched {wm[0, 0]:.3f}")

    rng = np.random.default_rng(7)
    rows = []
    print(f"\n=== B. Whole gene and mature protein (point estimate, 2.5-97.5 percentiles of {a.draws} genome draws, seed 7)")
    res = compare(V, G, "exp", rng, a.draws)
    show("whole gene (signal peptide kept)", res)
    rows += rows_of("whole_gene", res)
    Vm = V[~V.in_sp]
    res = compare(Vm, G, "exp", rng, a.draws, "N_mat", "S_mat")
    show("mature protein (variable positions and sites of the signal peptide removed)", res)
    rows += rows_of("mature", res)
    nsp = V[V.in_sp & V.exp]
    print(f"  variable positions removed from signal peptides: {len(nsp)} of {int(V.exp.sum())} in exported genes "
          f"({int((nsp.mt == 'N').sum())} N, {int((nsp.mt == 'S').sum())} S); exported genes without a cleavage site: "
          f"{int((G.exp & (G.sp_codons == 0)).sum())}")
    Gs = G[G.exp]
    sp_n = Gs.N_sp.sum()
    sp_s = Gs.S_sp.sum()
    nn = ((nsp.mt == "N") & nsp.cat.isin(["private_rare", "private_common", "shared"])).sum()
    ss = ((nsp.mt == "S") & nsp.cat.isin(["private_rare", "private_common", "shared"])).sum()
    print(f"  signal peptides alone, all polymorphic classes: N/S per site {(nn / sp_n) / (ss / sp_s):.3f}")
    for lab, gsel in [("matched", ~G.drk), ("dark", G.drk)]:
        res = compare(Vm[Vm.gene.isin(G.gene[gsel])], G[gsel], "exp", rng, a.draws, "N_mat", "S_mat")
        show(f"mature protein, genes {lab}", res)
        rows += rows_of(f"mature_{lab}", res)

    print("\n=== C. By signal-peptide class (mature protein; each class against all internal genes of the same genomes)")
    classes = [("Sec/SPI", ["SP"]), ("Sec/SPII lipoprotein", ["LIPO"]), ("Tat (SPI and SPII)", ["TAT", "TATLIPO"]), ("Sec/SPIII pilin-like", ["PILIN"])]
    print("  exported genes per class:", G[G.exp].sp_class.value_counts().to_dict())
    for lab, cl in classes:
        sel = (~G.exp) | G.sp_class.isin(cl)
        Gc = G[sel].copy()
        Gc["foc"] = Gc.exp
        Vc = Vm[Vm.gene.isin(Gc.gene)].copy()
        Vc["foc"] = Vc.exp
        nf = int(Gc.foc.sum())
        if nf < 50:
            print(f"  {lab}: {nf} genes; not estimated")
            continue
        res = compare(Vc, Gc, "foc", rng, a.draws, "N_mat", "S_mat")
        show(f"{lab}", res)
        rows += rows_of(f"class_{cl[0]}_mature", res)
        res = compare(V[V.gene.isin(Gc.gene)].assign(foc=lambda d: d.exp), Gc, "foc", rng, a.draws)
        rows += rows_of(f"class_{cl[0]}_whole", res)
        print(f"    whole gene: " + "; ".join(f"{c} {fmt(res['ratio'][i], res['lo'][i], res['hi'][i])}" for i, c in enumerate(CATS)))

    print("\n=== D. Genome quality and lineage")
    tx = pd.read_csv(a.taxonomy, sep="\t").set_index("genome")
    gu = pd.read_csv(a.gunc, sep="\t").set_index("genome")
    gens = sorted(G.genome.unique())
    comp = tx.checkm_completeness.reindex(gens)
    cont = tx.contamination.reindex(gens)
    lin = tx.canonical_gtdb_r232_classification.reindex(gens).str.split(";", expand=True)
    hq = [g for g in gens if comp[g] >= 90 and cont[g] < 5]
    gp = [g for g in gens if str(gu.gunc_status.get(g, "")) == "pass"]
    print(f"  genomes: {len(gens)}; >=90% complete and <5% contaminated: {len(hq)}; GUNC pass: {len(gp)}; "
          f"median completeness {comp.median():.1f}%")
    for lab, keep in [("completeness >=90%, contamination <5%", hq), ("GUNC pass", gp),
                      ("completeness >=70%, contamination <5%", [g for g in gens if comp[g] >= 70 and cont[g] < 5])]:
        Gq = G[G.genome.isin(keep)]
        if Gq.genome.nunique() < 5:
            print(f"  {lab}: {Gq.genome.nunique()} genomes; not estimated")
            continue
        for tag, Vx, nc, sc in [("whole", V, "N_sites", "S_sites"), ("mature", Vm, "N_mat", "S_mat")]:
            res = compare(Vx[Vx.genome.isin(keep)], Gq, "exp", rng, a.draws, nc, sc)
            show(f"{lab}, {tag}", res)
            rows += rows_of(f"quality_{lab.split(',')[0].replace(' ', '').replace('>=', 'ge').replace('%', '')}_{tag}", res)
    order = lin[3].fillna("o__")
    family = lin[4].fillna("f__")
    print("  orders among the genomes used:", order.value_counts().to_dict())
    print("  families:", family.value_counts().to_dict())
    for lev, lab in [(family, "family"), (order, "order")]:
        blk = {g: (lev[g] if lev[g] not in ("o__", "f__", "") else "genome::" + g) for g in gens}
        for tag, Vx, nc, sc in [("whole", V, "N_sites", "S_sites"), ("mature", Vm, "N_mat", "S_mat")]:
            res = compare(Vx, G, "exp", rng, a.draws, nc, sc, blocks=blk)
            show(f"{tag}, {lab}s resampled as blocks ({len(set(blk.values()))} blocks)", res)
            rows += rows_of(f"blocks_{lab}_{tag}", res)
    for o in order.value_counts().index:
        keep = [g for g in gens if order[g] != o]
        for tag, Vx, nc, sc in [("whole", V, "N_sites", "S_sites"), ("mature", Vm, "N_mat", "S_mat")]:
            res = compare(Vx[Vx.genome.isin(keep)], G[G.genome.isin(keep)], "exp", rng, a.draws, nc, sc)
            show(f"{tag}, without order {o} ({len(gens) - len(keep)} genomes)", res)
            rows += rows_of(f"leave_out_{o}_{tag}", res)
        sub = [g for g in gens if order[g] == o]
        if len(sub) >= 5:
            res = compare(Vm[Vm.genome.isin(sub)], G[G.genome.isin(sub)], "exp", rng, a.draws, "N_mat", "S_mat")
            show(f"mature, order {o} alone", res)
            rows += rows_of(f"only_{o}_mature", res)

    print("\n=== E. Frequency spectrum (mature protein)")
    Vs = Vm[Vm.cat != "fixed"].copy()
    bins = [0, 0.1, 0.2, 0.3, 0.4, 0.51]
    lab_b = ["0.05-0.10", "0.10-0.20", "0.20-0.30", "0.30-0.40", "0.40-0.50"]
    Vs["fbin"] = ""
    pr = Vs.cat.str.startswith("private")
    Vs.loc[pr, "fbin"] = "private " + pd.cut(Vs.maf_max[pr], bins, labels=lab_b, right=False).astype(str)
    sh = Vs.cat == "shared"
    Vs.loc[sh, "fbin"] = "shared " + pd.cut(Vs.maf_mean[sh], bins, labels=lab_b, right=False).astype(str)
    fcats = [f"private {x}" for x in lab_b] + [f"shared {x}" for x in lab_b]
    res = compare(Vs, G, "exp", rng, a.draws, "N_mat", "S_mat", cats=fcats, catcol="fbin")
    show("minor-allele frequency (largest at the one site for private positions; mean over mixed sites for shared)", res, fcats)
    rows += rows_of("spectrum_maf", res, fcats)
    Vs["nbin"] = np.where(Vs.n_poly_sites <= 1, "1 site", np.where(Vs.n_poly_sites == 2, "2 sites",
                 np.where(Vs.n_poly_sites <= 4, "3-4 sites", "5+ sites")))
    ncats = ["1 site", "2 sites", "3-4 sites", "5+ sites"]
    res = compare(Vs, G, "exp", rng, a.draws, "N_mat", "S_mat", cats=ncats, catcol="nbin")
    show("number of sites at which the position is mixed", res, ncats)
    rows += rows_of("spectrum_sites", res, ncats)
    # within-class change of N/S with frequency: (N/S intermediate)/(N/S rare)
    gen = sorted(G.genome.unique())
    cnt, st = arrays(Vm, G, gen, "exp", "N_mat", "S_mat")
    def slope(c):
        w = c[:, :, 0] / c[:, :, 1]
        return w[:, 1] / w[:, 0], w[:, 2] / w[:, 0]
    c0 = cnt.sum(0)
    p_common, p_shared = slope(c0)
    bc, bs = [], []
    for _ in range(a.draws):
        idx = rng.integers(0, len(gen), len(gen))
        x, y = slope(cnt[idx].sum(0))
        bc.append(x)
        bs.append(y)
    bc, bs = np.array(bc), np.array(bs)
    for i, cl in enumerate(["internal", "exported"]):
        print(f"  {cl}: (N/S common within one site)/(N/S rare) {fmt(p_common[i], *np.percentile(bc[:, i], [2.5, 97.5]))};"
              f" (N/S shared)/(N/S rare) {fmt(p_shared[i], *np.percentile(bs[:, i], [2.5, 97.5]))}")

    print("\n=== F. Is the excess spread over genes or concentrated? (mature protein, polymorphic positions)")
    poly = Vm[Vm.cat != "fixed"]
    gN = poly[poly.mt == "N"].groupby("gene").size()
    gS = poly[poly.mt == "S"].groupby("gene").size()
    gR = poly[(poly.mt == "N") & (poly.cat == "private_rare")].groupby("gene").size()
    gRs = poly[(poly.mt == "S") & (poly.cat == "private_rare")].groupby("gene").size()
    gI = poly[(poly.mt == "N") & (poly.cat != "private_rare")].groupby("gene").size()
    gIs = poly[(poly.mt == "S") & (poly.cat != "private_rare")].groupby("gene").size()
    H = G.set_index("gene")[["genome", "exp", "drk", "N_mat", "S_mat", "length"]].copy()
    for nm, s in [("N", gN), ("S", gS), ("N_rare", gR), ("S_rare", gRs), ("N_int", gI), ("S_int", gIs)]:
        H[nm] = s.reindex(H.index).fillna(0).astype(int)
    H["pNpS"] = ((H.N + 0.5) / H.N_mat) / ((H.S + 0.5) / H.S_mat)
    # genome-centred gene-level log ratio (removes differences in diversity between genomes)
    H["lr"] = np.log(H.pNpS)
    H["lr_c"] = H.lr - H.groupby("genome").lr.transform(lambda x: x[~H.loc[x.index, "exp"]].median())
    for mins in [5, 10]:
        Hm = H[H.S >= mins]
        qs = [0.1, 0.25, 0.5, 0.75, 0.9]
        qi = Hm[~Hm.exp].lr_c.quantile(qs)
        qe = Hm[Hm.exp].lr_c.quantile(qs)
        thr = Hm[~Hm.exp].lr_c.quantile(0.95)
        above = (Hm[Hm.exp].lr_c > thr).mean()
        print(f"  genes with >= {mins} silent variants: internal {int((~Hm.exp).sum())}, exported {int(Hm.exp.sum())}")
        print("    exported/internal ratio of gene-level pN/pS (genome-centred) at quantiles "
              + ", ".join(f"{int(q * 100)}%: {np.exp(e - i):.2f}" for q, i, e in zip(qs, qi, qe)))
        print(f"    exported genes above the 95th percentile of internal genes: {100 * above:.1f}% (5% expected without a shift)")
        # bootstrap of the quantile ratios over genomes
        gens_m = sorted(Hm.genome.unique())
        byg = {g: d for g, d in Hm.groupby("genome")}
        bq = []
        for _ in range(500):
            pick = rng.integers(0, len(gens_m), len(gens_m))
            d = pd.concat([byg[gens_m[k]] for k in pick])
            bq.append(np.exp(d[d.exp].lr_c.quantile(qs).values - d[~d.exp].lr_c.quantile(qs).values))
        bq = np.array(bq)
        lo, hi = np.percentile(bq, [2.5, 97.5], axis=0)
        print("    intervals (500 genome draws): " + ", ".join(f"{int(q * 100)}%: {l:.2f}-{h:.2f}" for q, l, h in zip(qs, lo, hi)))
        rows += [dict(analysis=f"gene_quantile_ratio_minS{mins}", category=f"q{int(q * 100)}", ratio=np.exp(e - i), ci_low=l, ci_high=h,
                      n_genes=len(Hm), n_focal_genes=int(Hm.exp.sum())) for q, i, e, l, h in zip(qs, qi, qe, lo, hi)]
    # excess per exported gene relative to the internal N/S of its genome
    Hi = H[~H.exp].groupby("genome")[["N", "S", "N_mat", "S_mat"]].sum()
    w_int = (Hi.N / Hi.N_mat) / (Hi.S / Hi.S_mat)
    He = H[H.exp].copy()
    eg = He.groupby("genome")[["S", "S_mat"]].sum()
    He["E"] = He.N_mat * (He.genome.map(eg.S / eg.S_mat)) * He.genome.map(w_int)
    He["x"] = He.N - He.E
    tot = He.N.sum() - He.E.sum()
    xs = He.x.sort_values(ascending=False)
    for f in [0.01, 0.05, 0.10, 0.25]:
        k = int(round(f * len(xs)))
        print(f"  top {int(f * 100)}% of exported genes ({k}) by excess protein-changing variants hold {100 * xs.iloc[:k].sum() / tot:.0f}% of the net excess "
              f"({tot:.0f} variants over {He.E.sum():.0f} expected)")
    # same statistic for internal genes relative to their own genome rate (benchmark of gene-to-gene heterogeneity)
    Hn = H[~H.exp].copy()
    ig = Hn.groupby("genome")[["S", "S_mat"]].sum()
    Hn["E"] = Hn.N_mat * Hn.genome.map(ig.S / ig.S_mat) * Hn.genome.map(w_int)
    Hn["x"] = Hn.N - Hn.E
    pos_e = He.x.clip(lower=0).sort_values(ascending=False)
    pos_i = Hn.x.clip(lower=0).sort_values(ascending=False)
    for f in [0.05]:
        print(f"  share of all positive gene deviations held by the top {int(f * 100)}% of genes: exported {100 * pos_e.iloc[:int(f * len(pos_e))].sum() / pos_e.sum():.0f}%, "
              f"internal {100 * pos_i.iloc[:int(f * len(pos_i))].sum() / pos_i.sum():.0f}%")
    # trimmed ratios: drop the top k% of genes by gene-level pN/pS in each class, recompute the pooled ratio
    for f in [0.0, 0.05, 0.10, 0.25]:
        keep = []
        for e in (False, True):
            d = H[H.exp == e]
            thr = d.lr_c.quantile(1 - f) if f > 0 else np.inf
            keep.append(d[d.lr_c <= thr])
        K = pd.concat(keep)
        for cl in ["rare", "int"]:
            pass
        r = {}
        for e in (False, True):
            d = K[K.exp == e]
            r[e] = ((d.N.sum() / d.N_mat.sum()) / (d.S.sum() / d.S_mat.sum()),
                    (d.N_rare.sum() / d.N_mat.sum()) / (d.S_rare.sum() / d.S_mat.sum()),
                    (d.N_int.sum() / d.N_mat.sum()) / (d.S_int.sum() / d.S_mat.sum()))
        print(f"  top {int(f * 100):2d}% of genes by pN/pS removed in each class: exported/internal N/S all polymorphic {r[True][0] / r[False][0]:.2f}, "
              f"rare {r[True][1] / r[False][1]:.2f}, common or shared {r[True][2] / r[False][2]:.2f}")
        rows.append(dict(analysis="trimmed_top_genes", category=f"top{int(f * 100)}pct_removed", ratio=r[True][0] / r[False][0],
                         n_genes=len(K), n_focal_genes=int(K.exp.sum())))
    # gene-level test for an excess of protein-changing variants at intermediate frequency over rare ones
    print("  genes in which N/S of common or shared variants exceeds N/S of rare variants (one-sided Fisher test P<0.05):")
    for e, lab in [(False, "internal"), (True, "exported")]:
        d = H[(H.exp == e) & (H.N_int + H.S_int >= 5) & (H.N_rare + H.S_rare >= 5)]
        p = np.array([fisher_exact([[a_, b_], [c_, d_]], alternative="greater")[1]
                      for a_, b_, c_, d_ in zip(d.N_int, d.S_int, d.N_rare, d.S_rare)])
        print(f"    {lab}: {int((p < 0.05).sum())} of {len(d)} genes ({100 * (p < 0.05).mean():.1f}%)")
        rows.append(dict(analysis="gene_intermediate_excess", category=lab, n_genes=len(d), n_focal_genes=int((p < 0.05).sum()),
                         ratio=float((p < 0.05).mean())))
    pd.DataFrame(rows).to_csv(f"{a.out}/constraint_results.tsv", sep="\t", index=False, float_format="%.4f")
    H.reset_index().to_csv(f"{a.out}/constraint_gene_level.tsv.gz", sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
