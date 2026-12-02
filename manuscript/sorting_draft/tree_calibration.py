#!/usr/bin/env python3
"""Diagnostic: why is the tree test (tree_markers.py) anti-conservative when the habitat variable is independent of the
phylogeny? Habitat values are drawn independently for each species (normal, mean and SD of the observed variable;
phylogenetic share 0 as in null_sim.py), and the tree test is computed on the real families in three ways:
  ols      as tree_markers.py: lambda by maximum likelihood on the default grid (1.0 ... 0.3), ordinary least squares t
           on the contrasts (regression through the origin after removing the covariate contrasts);
  hc0      same contrasts and estimate, heteroscedasticity-consistent (White HC0) standard error;
  ols_l0   ordinary least squares with lambda 0 added to the grid (the true value of this null).
Reports per simulation and variable the share of families with P < 0.05 and the number at BH q < 0.05.
Usage: tree_calibration.py IN OUT NSIM   (IN as for perm_nulls.py). Seeds: default_rng(7000 + sim).
Command used (2 Dec 2026): python3 tree_calibration.py <in> tree_calibration.tsv 3"""
import sys, os, gzip, copy, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import t as tdist, norm
from Bio import Phylo
IN, OUT, NSIM = sys.argv[1], sys.argv[2], int(sys.argv[3]); sys.setrecursionlimit(100000)
covs = ['completeness', 'contamination', 'size']
T = pd.read_csv(f'{IN}/genome_traits.tsv', sep='\t', low_memory=False).set_index('mag'); T['size'] = np.log10(T['size_bp'] / (T['completeness'] / 100))
P = pd.read_csv(f'{IN}/q4_species_pref.tsv', sep='\t').set_index('mag')
mags = list(T.index); mi = {m: i for i, m in enumerate(mags)}; rows, cols, ogs = [], [], []
for l in gzip.open(f'{IN}/og_by_species.tsv.gz', 'rt'):
    og, d, sps = l.rstrip('\n').split('\t'); s = [mi[x] for x in sps.split(',') if x in mi]
    if len(s) < 20: continue
    rows += s; cols += [len(ogs)] * len(s); ogs.append(og)
X = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(mags), len(ogs)))
def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)
def contrasts(tree, keep):
    tips = []; C = []; V = []
    def rec(cl):
        bl = cl.branch_length or 0.0
        if cl.is_terminal():
            if cl.name not in keep: return None
            tips.append(cl.name); return ({len(tips) - 1: 1.0}, bl)
        ch = [x for x in (rec(c) for c in cl.clades) if x is not None]
        if not ch: return None
        cur = ch[0]
        for nxt in ch[1:]:
            (wa, va), (wb, vb) = cur, nxt
            va = max(va, 1e-6); vb = max(vb, 1e-6); sd = np.sqrt(va + vb)
            row = {k: w / sd for k, w in wa.items()}
            for k, w in wb.items(): row[k] = row.get(k, 0) - w / sd
            C.append(row); V.append(va + vb)
            wn = {k: w * (1 / va) / (1 / va + 1 / vb) for k, w in wa.items()}
            for k, w in wb.items(): wn[k] = wn.get(k, 0) + w * (1 / vb) / (1 / va + 1 / vb)
            cur = (wn, va * vb / (va + vb))
        w, v = cur; return (w, v + bl)
    rec(tree.root); M = np.zeros((len(C), len(tips)), dtype=np.float32)
    for i, row in enumerate(C): M[i, list(row.keys())] = list(row.values())
    return M, np.array(V), tips
def transform(tree, lam):
    t = copy.deepcopy(tree)
    def rec(cl, depth):
        bl = cl.branch_length or 0.0
        if cl.is_terminal(): cl.branch_length = bl + (1 - lam) * depth; return
        if cl is not t.root: cl.branch_length = lam * bl
        for c in cl.clades: rec(c, depth + (bl if cl is not t.root else 0.0))
    rec(t.root, 0.0); return t
trees = [Phylo.read(f'{IN}/{x}', 'newick') for x in ('bac120.tree', 'ar53.tree')]
cache = {}
def fit(sel, yv, grid):
    best = None
    for lam in grid:
        if (lam, len(sel)) not in cache: cache[(lam, len(sel))] = [contrasts(transform(tr, lam), sel) for tr in trees]
        CT = cache[(lam, len(sel))]
        yc = np.concatenate([M @ np.array([yv[m] for m in tp], np.float32) for M, V, tp in CT])
        Cc = np.vstack([M @ T.loc[tp, covs].to_numpy(np.float32) for M, V, tp in CT])
        yr = yc - Cc @ np.linalg.lstsq(Cc, yc, rcond=None)[0]; V = np.concatenate([V for M, V, tp in CT]); k = len(yr)
        ll = -0.5 * k * np.log(yr @ yr / k) - 0.5 * np.log(V).sum()
        if best is None or ll > best[0]: best = (ll, lam, CT, yr, Cc)
    return best
out = []
for sim in range(1, NSIM + 1):
    rng = np.random.default_rng(7000 + sim)
    for key, col, ncol in [('RS', 'RS_all', 'RS_all_n'), ('RD', 'RD_all', 'RD_all_n'), ('DS', 'DS_all', 'DS_all_n'), ('km', 'km_all', 'km_all_nsite')]:
        ok = P[col].notna() & np.isfinite(P[col]) & (P[ncol] >= 10)
        sel = sorted(m for m in P.index[ok] if m in mi and pd.notna(T.completeness[m])); selset = set(sel)
        obs = P.loc[sel, col].to_numpy(float); yv = dict(zip(sel, obs.mean() + obs.std() * rng.normal(0, 1, len(sel))))
        for method, grid in (('ols', [1.0, 0.95, 0.9, 0.8, 0.7, 0.5, 0.3]), ('ols_l0', [1.0, 0.95, 0.9, 0.8, 0.7, 0.5, 0.3, 0.1, 0.0])):
            ll, lam, CT, yr, Cc = fit(selset, yv, grid); k = len(yr); df = k - 4; Q, _ = np.linalg.qr(Cc)
            ts = {m: np.full(len(ogs), np.nan) for m in (['ols', 'hc0'] if method == 'ols' else ['ols_l0'])}
            for a in range(0, len(ogs), 4000):
                j = np.arange(a, min(len(ogs), a + 4000))
                Xt = [X[[mi[m] for m in tp]][:, j].toarray() for M, V, tp in CT]; ncar = sum(x.sum(0) for x in Xt); ntip = sum(len(tp) for M, V, tp in CT)
                Xc = np.vstack([M @ x for (M, V, tp), x in zip(CT, Xt)]).astype(np.float64); Xc -= Q @ (Q.T @ Xc)
                ss = (Xc ** 2).sum(0); bad = (ncar < 5) | (ntip - ncar < 5) | (ss < 1e-8); y = yr.astype(np.float64)
                xy = Xc.T @ y; r = xy / np.sqrt(np.maximum(ss, 1e-12) * (y @ y)); r = np.clip(r, -0.999999, 0.999999)
                t_ols = r * np.sqrt(df / (1 - r * r)); t_ols[bad] = np.nan
                if method == 'ols':
                    beta = xy / np.maximum(ss, 1e-12)
                    meat = (Xc ** 2).T @ (y ** 2) - 2 * beta * ((Xc ** 3).T @ y) + beta ** 2 * (Xc ** 4).sum(0)
                    t_hc = beta / np.sqrt(np.maximum(meat, 1e-30) / np.maximum(ss, 1e-12) ** 2); t_hc[bad] = np.nan
                    ts['ols'][j] = t_ols; ts['hc0'][j] = t_hc
                else: ts['ols_l0'][j] = t_ols
            for m, tv in ts.items():
                v = tv[np.isfinite(tv)]; p = 2 * tdist.sf(np.abs(v), df)
                out.append(dict(sim=sim, var=key, method=m, lam=lam, tested=len(v), share_p05=float((p < .05).mean()), bh05=int((bh(p) < .05).sum())))
                print(out[-1], flush=True)
pd.DataFrame(out).to_csv(OUT, sep='\t', index=False)
