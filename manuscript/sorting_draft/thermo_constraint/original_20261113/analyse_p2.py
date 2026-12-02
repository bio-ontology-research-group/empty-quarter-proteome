#!/usr/bin/env python3
"""P2: why do exported proteins change fast? Three-way test on the 237 desert archaeal species.
Input: inStrain profiles per site-visit (p2/out/is_st/<unit>/*_gene_info.tsv, *_SNVs.tsv) and p2/out/gene_classes.tsv.
For every variable position in a gene that is well covered at >=3 sites it asks: is the position
  private  = mixed within one site only,
  shared   = mixed within two or more sites (the same position keeps two versions in several places),
  fixed    = never mixed, but different sites carry different versions.
It then compares protein-changing (N) with silent (S) changes, per site, for exported and internal genes of the same genomes.
Usage: analyse_p2.py [min_sites=3] [min_cov=5] [min_breadth=0.8]"""
import sys, glob, os, collections, numpy as np, pandas as pd
MINSITES = int(sys.argv[1]) if len(sys.argv) > 1 else 3
MINCOV = float(sys.argv[2]) if len(sys.argv) > 2 else 5
MINB = float(sys.argv[3]) if len(sys.argv) > 3 else 0.8
D = os.environ.get("P2_DIR", os.path.dirname(os.path.abspath(__file__))); rng = np.random.default_rng(1)
gc = pd.read_csv(f"{D}/out/gene_classes.tsv", sep="\t", dtype={"partial": str})
gc = gc[(gc.partial == "00") & (gc.length >= 300) & gc.exported.isin(["True", "False", True, False]) & gc.dark.isin(["True", "False", True, False])].copy()
gc["exp"] = gc.exported.astype(str) == "True"; gc["drk"] = gc.dark.astype(str) == "True"
gc = gc.set_index("gene")
units = sorted(os.path.basename(p) for p in glob.glob(f"{D}/out/is_st/*") if os.path.isdir(p) and glob.glob(p + "/*_gene_info.tsv"))
site = {u: u.split("_")[0] for u in units}; trip = {u: u.split("_")[1] for u in units}
callable_ = collections.defaultdict(dict)      # gene -> {unit: coverage}
state = collections.defaultdict(dict)          # (gene,pos) -> {unit: (kind, base, freq)}
mtype = {}
for u in units:
    gi = pd.read_csv(glob.glob(f"{D}/out/is_st/{u}/*_gene_info.tsv")[0], sep="\t", usecols=["gene", "coverage", "breadth_minCov"])
    gi = gi[(gi.coverage >= MINCOV) & (gi.breadth_minCov >= MINB) & gi.gene.isin(gc.index)]
    ok = set(gi.gene)
    for g, c in zip(gi.gene, gi.coverage): callable_[g][u] = c
    f = glob.glob(f"{D}/out/is_st/{u}/*_SNVs.tsv")
    if not f or not ok: continue
    sv = pd.read_csv(f[0], sep="\t", usecols=["position", "position_coverage", "allele_count", "ref_base", "con_base", "var_base", "con_freq", "var_freq", "gene", "mutation_type", "class"])
    sv = sv[sv.gene.isin(ok) & sv.mutation_type.isin(["N", "S"]) & (sv.position_coverage >= MINCOV)]
    for r in sv.itertuples(index=False):
        k = (r.gene, r.position)
        if r._10 == "SNS": state[k][u] = ("A", r.con_base, 0.0)
        elif r.allele_count >= 2: state[k][u] = ("P", r.con_base + r.var_base, float(r.var_freq))
        else: continue
        mtype.setdefault(k, r.mutation_type)
genes_ok = {g: us for g, us in callable_.items() if len({site[u] for u in us}) >= MINSITES}
print(f"units {len(units)}; genes well covered at >={MINSITES} sites: {len(genes_ok)} in {gc.loc[list(genes_ok)].genome.nunique()} genomes")
rows = []
for (g, pos), st in state.items():
    us = genes_ok.get(g)
    if us is None: continue
    psites = {site[u] for u, s in st.items() if s[0] == "P" and u in us}
    fixed = collections.defaultdict(set)
    for u in us:
        s = st.get(u)
        if s is None: fixed[site[u]].add("ref")
        elif s[0] == "A": fixed[site[u]].add(s[1])
    fixed_sites = {s: v for s, v in fixed.items() if s not in psites}
    versions = set().union(*fixed_sites.values()) if fixed_sites else set()
    if len(psites) >= 2: cat = "shared"
    elif len(psites) == 1: cat = "private_rare" if max(s[2] for u, s in st.items() if s[0] == "P" and u in us) < 0.2 else "private_common"
    elif len(versions) >= 2: cat = "fixed"
    else: cat = "refdiff"      # every covered site carries the same non-reference version: not informative
    rows.append((g, pos, mtype[(g, pos)], cat, len(psites), len(fixed)))
V = pd.DataFrame(rows, columns=["gene", "pos", "mt", "cat", "n_poly_sites", "n_sites"])
V = V[V.cat != "refdiff"].join(gc[["genome", "exp", "drk"]], on="gene")
G = gc.loc[list(genes_ok), ["genome", "exp", "drk", "N_sites", "S_sites"]].copy()
V.to_csv(f"{D}/out/p2_variable_positions.tsv.gz", sep="\t", index=False)
cats = ["private_rare", "private_common", "shared", "fixed"]
def table(V, G, key):
    out = {}
    for cls, gsub in G.groupby(key):
        v = V[V[key] == cls] if not isinstance(key, list) else V[(V[key] == pd.Series(cls, index=key)).all(axis=1)]
        Ns, Ss = gsub.N_sites.sum(), gsub.S_sites.sum()
        for c in cats:
            n = ((v.cat == c) & (v.mt == "N")).sum(); s = ((v.cat == c) & (v.mt == "S")).sum()
            out[(cls, c)] = (n, s, (n / Ns) / (s / Ss) if s else np.nan, 1000 * s / Ss, 1000 * n / Ns)
    return out
def boot(V, G, key="exp", B=500):
    gen = np.array(sorted(G.genome.unique())); Vg = {g: d for g, d in V.groupby("genome")}; Gg = {g: d for g, d in G.groupby("genome")}
    res = collections.defaultdict(list)
    for b in range(B):
        pick = rng.choice(gen, len(gen))
        Vb = pd.concat([Vg[g] for g in pick if g in Vg]); Gb = pd.concat([Gg[g] for g in pick])
        t = table(Vb, Gb, key)
        for c in cats:
            a, i = t.get((True, c)), t.get((False, c))
            if a and i and i[2] > 0: res[("ratio", c)].append(a[2] / i[2])
            if a and i and i[3] > 0: res[("silent", c)].append(a[3] / i[3])
        for cls in (True, False):
            p = [t[(cls, c)] for c in ("private_rare", "private_common")]; n = sum(x[0] for x in p); s = sum(x[1] for x in p); f = t[(cls, "fixed")]; sh = t[(cls, "shared")]
            if s and n and f[1] and sh[1]:
                res[("fix_vs_poly", cls)].append((f[0] / f[1]) / (n / s)); res[("shared_vs_private", cls)].append((sh[0] / sh[1]) / (n / s))
        if res[("fix_vs_poly", True)] and len(res[("fix_vs_poly", True)]) == len(res[("fix_vs_poly", False)]):
            pass
    return res
def ci(x): x = np.array(x); return f"{np.median(x):.2f} ({np.percentile(x, 2.5):.2f} to {np.percentile(x, 97.5):.2f})"
def report(V, G, title):
    print(f"\n=== {title}: genes {len(G)} (exported {int(G.exp.sum())}), genomes {G.genome.nunique()}, variable positions {len(V)}")
    t = table(V, G, "exp")
    print("class     category        N      S   N/S per site   silent per 1000 S sites   changing per 1000 N sites")
    for cls in (False, True):
        for c in cats:
            n, s, w, ds, dn = t[(cls, c)]; print(f"{'exported' if cls else 'internal':9s} {c:14s} {n:6d} {s:6d}   {w:6.3f}        {ds:8.3f}                {dn:8.3f}")
    r = boot(V, G)
    for c in cats: print(f"  exported/internal N/S ratio, {c:14s}: {ci(r[('ratio', c)])}   silent density ratio: {ci(r[('silent', c)])}")
    for cls in (False, True):
        print(f"  {'exported' if cls else 'internal'}: (N/S fixed between sites) / (N/S private): {ci(r[('fix_vs_poly', cls)])};  (N/S shared) / (N/S private): {ci(r[('shared_vs_private', cls)])}")
    a, b = np.array(r[("fix_vs_poly", True)]), np.array(r[("fix_vs_poly", False)]); m = min(len(a), len(b))
    print(f"  exported minus internal, fixed-vs-private: {ci(a[:m] - b[:m])};  shared-vs-private: {ci(np.array(r[('shared_vs_private', True)])[:m] - np.array(r[('shared_vs_private', False)])[:m])}")
report(V, G, "all genes")
report(V[~V.drk], G[~G.drk], "genes with a database match")
report(V[V.drk], G[G.drk], "genes without a database match (unknown)")
# persistence over visits: positions mixed at the early visit of a site, are they still mixed at a later visit?
pers = collections.Counter()
for (g, pos), st in state.items():
    us = genes_ok.get(g)
    if us is None or g not in gc.index: continue
    bysite = collections.defaultdict(list)
    for u in us: bysite[site[u]].append(u)
    for s, ul in bysite.items():
        if len(ul) < 2: continue
        ul = sorted(ul, key=lambda u: trip[u]); a, b = st.get(ul[0]), st.get(ul[-1])
        ka = a[0] if a else "R"; kb = b[0] if b else "R"
        if ka == "P": pers[(bool(gc.exp[g]), mtype[(g, pos)], "mixed_first", kb == "P")] += 1
        if ka == "A": pers[(bool(gc.exp[g]), mtype[(g, pos)], "fixedalt_first", kb == "A" and b[1] == a[1])] += 1
print("\n=== same site, first versus last visit")
for e in (False, True):
    for mt in "NS":
        for k in ("mixed_first", "fixedalt_first"):
            y, n = pers[(e, mt, k, True)], pers[(e, mt, k, False)]
            if y + n: print(f"{'exported' if e else 'internal'} {mt} {k}: kept {y}/{y + n} = {y / (y + n):.2f}")
