#!/usr/bin/env python3
"""Habitat markers with phylogenetic covariance: regression on phylogenetically independent contrasts.
Trees: FastTree (LG+gamma) from the GTDB-Tk marker alignments of the species genomes, bacteria and archaea separately.
For each habitat variable, the tree is pruned to the species used; contrasts of the habitat variable, of the covariates
(completeness, contamination, log genome size) and of the presence of every family are computed (Felsenstein 1985),
and the family contrast is regressed on the habitat contrast through the origin after removing the covariate contrasts.
Branch lengths are transformed with Pagel's lambda (internal branches multiplied by lambda, terminal branches extended
to keep root-to-tip distances), lambda chosen by maximum likelihood for the habitat variable.
Usage: d_tree_markers.py <dir with inputs> <bac tree> <arc tree> <main result table> <out prefix>

sens_tree_markers_cov.py (2 Dec 2026): copy of tree_markers.py (md5 83663c593cc820b653f08d040c298401) in which the
covariate contrasts are read from the environment variable TREE_COVS (comma-separated columns of genome_traits.tsv;
default completeness,contamination,size as in tree_markers.py) and the degrees of freedom are reduced by their number.
Species with a missing covariate must be removed beforehand (their preference set to missing).
Command (growth-rate covariates): TREE_COVS=completeness,contamination,size,log_dt python3 sens_tree_markers_cov.py IN
  bac120.tree ar53.tree IN_main.tsv.gz OUT"""
import os
COVS = os.environ.get('TREE_COVS', 'completeness,contamination,size').split(',')
import sys, gzip, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import t as tdist
from Bio import Phylo
d, tb, ta, main, out = sys.argv[1:6]
sys.setrecursionlimit(100000)
T = pd.read_csv(f'{d}/genome_traits.tsv', sep='\t', low_memory=False).set_index('mag'); T['size'] = np.log10(T['size_bp'] / (T['completeness'] / 100))
P = pd.read_csv(f'{d}/q4_species_pref.tsv', sep='\t').set_index('mag')
R = pd.read_csv(main, sep='\t').set_index('og')
mags = list(T.index); mi = {m: i for i, m in enumerate(mags)}
rows, cols, ogs = [], [], []
for l in gzip.open(f'{d}/og_by_species.tsv.gz', 'rt'):
    og, dk, sps = l.rstrip('\n').split('\t'); s = [mi[x] for x in sps.split(',') if x in mi]
    if len(s) < 20: continue
    rows += s; cols += [len(ogs)] * len(s); ogs.append(og)
X = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(mags), len(ogs)))
assert ogs == list(R.index)
def load(path):
    t = Phylo.read(path, 'newick'); return t
def contrasts(tree, keep, lam):
    """Return (C, v): contrast matrix (n-1 x n) over tips in order `tips`, and tips list."""
    tips = []; C = []; V = []
    def rec(cl, depth_parent):
        # returns (weight vector as dict tip_index->w, branch length incl. correction) or None
        bl = cl.branch_length or 0.0
        if cl.is_terminal():
            if cl.name not in keep: return None
            tips.append(cl.name); return ({len(tips) - 1: 1.0}, bl, True)
        ch = [x for x in (rec(c, 0) for c in cl.clades) if x is not None]
        if not ch: return None
        cur = ch[0]
        for nxt in ch[1:]:
            (wa, va, _), (wb, vb, _) = cur, nxt
            va = max(va, 1e-6); vb = max(vb, 1e-6); sd = np.sqrt(va + vb)
            row = {k: w / sd for k, w in wa.items()}
            for k, w in wb.items(): row[k] = row.get(k, 0) - w / sd
            C.append(row); V.append(va + vb)
            wn = {k: w * (1 / va) / (1 / va + 1 / vb) for k, w in wa.items()}
            for k, w in wb.items(): wn[k] = wn.get(k, 0) + w * (1 / vb) / (1 / va + 1 / vb)
            cur = (wn, va * vb / (va + vb), False)
        w, v, term = cur
        return (w, v + bl, term) if len(ch) > 1 else (w, v + bl, term)
    # lambda transform: applied through branch lengths before recursion
    rec(tree.root, 0)
    n = len(tips); M = np.zeros((len(C), n), dtype=np.float32)
    for i, row in enumerate(C):
        M[i, list(row.keys())] = list(row.values())
    return M, np.array(V), tips
def transform(tree, lam):
    """Pagel lambda on a copy of branch lengths: internal x lam, tips extended by (1-lam) x depth of their parent."""
    import copy
    t = copy.deepcopy(tree)
    def rec(cl, depth):
        bl = cl.branch_length or 0.0
        if cl.is_terminal(): cl.branch_length = bl + (1 - lam) * depth; return
        if cl is not t.root: cl.branch_length = lam * bl
        for c in cl.clades: rec(c, depth + (bl if cl is not t.root else 0.0))
    rec(t.root, 0.0); return t
def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)
trees = [load(x) for x in (tb, ta) if x != "none"]
res = pd.DataFrame(index=ogs); rng = np.random.default_rng(5)
for key, col, ncol, nm in [('RS', 'RS_all', 'RS_all_n', 'root-adjacent vs surface'), ('RD', 'RD_all', 'RD_all_n', 'root-adjacent vs subsurface'),
                           ('DS', 'DS_all', 'DS_all_n', 'subsurface vs surface'), ('km', 'km_all', 'km_all_nsite', 'position along transect')]:
    ok = P[col].notna() & np.isfinite(P[col]) & (P[ncol] >= 10)
    sel = set(m for m in P.index[ok] if m in mi and all(pd.notna(T.at[m, c]) for c in COVS))
    best = None
    for lam in [float(x) for x in __import__('os').environ.get('TREE_LAMBDAS', '1.0,0.95,0.9,0.8,0.7,0.5,0.3').split(',')]:
        Ms, Vs, tips = [], [], []
        for tr in trees:
            M, V, tp = contrasts(transform(tr, lam), sel, lam); Ms.append(M); Vs.append(V); tips.append(tp)
        yc = np.concatenate([M @ P.loc[tp, col].to_numpy(np.float32) for M, tp in zip(Ms, tips)])
        Cc = np.vstack([M @ T.loc[tp, COVS].to_numpy(np.float32) for M, tp in zip(Ms, tips)])
        yr = yc - Cc @ np.linalg.lstsq(Cc, yc, rcond=None)[0]; V = np.concatenate(Vs); k = len(yr)
        ll = -0.5 * k * np.log(yr @ yr / k) - 0.5 * np.log(V).sum()
        if best is None or ll > best[0]: best = (ll, lam, Ms, tips, yr, Cc)
    ll, lam, Ms, tips, yr, Cc = best; k = len(yr); df = k - len(COVS) - 1
    Q, _ = np.linalg.qr(Cc)                                              # orthonormal basis of covariate contrasts
    tested = R['t_' + key].notna().to_numpy(); t = np.full(len(ogs), np.nan); tp_ = np.full(len(ogs), np.nan)
    yp = yr * rng.choice([-1, 1], size=k); yp = yp[rng.permutation(k)]   # null: contrasts are exchangeable and symmetric
    idx = np.where(tested)[0]
    for a in range(0, len(idx), 4000):
        j = idx[a:a + 4000]
        Xt = [X[[mi[m] for m in tp]][:, j].toarray() for tp in tips]; ncar = sum(x.sum(0) for x in Xt); ntip = sum(len(tp) for tp in tips)
        Xc = np.vstack([M @ x for M, x in zip(Ms, Xt)]).astype(np.float64)
        Xc -= Q @ (Q.T @ Xc); ss = (Xc ** 2).sum(0); bad = (ncar < 5) | (ntip - ncar < 5) | (ss < 1e-8)
        for yy, tgt in ((yr, t), (yp, tp_)):
            r = (Xc.T @ yy) / np.sqrt(np.maximum(ss, 1e-12) * (yy @ yy)); r = np.clip(r, -0.999999, 0.999999); tt = r * np.sqrt(df / (1 - r * r)); tt[bad] = np.nan; tgt[j] = tt
    idx = idx[np.isfinite(t[idx])]
    p = 2 * tdist.sf(np.abs(t[idx]), df); q = bh(p); pp = 2 * tdist.sf(np.abs(tp_[idx]), df); qp = bh(pp)
    res['t_' + key] = t; qq = np.full(len(ogs), np.nan); qq[idx] = q; res['q_' + key] = qq
    m0 = (R['q_' + key] < .05).to_numpy(); sig = qq < .05; both = m0 & np.isfinite(t)
    print(f'== {nm}: species in trees {sum(len(x) for x in tips)} of {len(sel)}, contrasts {k}, lambda {lam}; families tested {len(idx)}')
    print(f'   markers at 5% FDR with the tree: {int(sig.sum())} (null {int((qp < .05).sum())}); markers of the main analysis {int(m0.sum())}, testable with the tree {int(both.sum())}; in both {int((sig & m0).sum())}')
    print(f'   main markers with the same direction under the tree {np.mean(np.sign(t[both]) == np.sign(R["t_" + key].to_numpy()[both])):.3f}; with |t|>2 and same direction {np.mean((np.sign(t[both]) == np.sign(R["t_" + key].to_numpy()[both])) & (np.abs(t[both]) > 2)):.3f}; correlation of t over all families {np.corrcoef(t[idx], R["t_" + key].to_numpy()[idx])[0, 1]:.3f}', flush=True)
res.to_csv(out + '.tsv.gz', sep='\t', float_format='%.4g')
qc = [c for c in res.columns if c.startswith('q_')]; print('tree markers of at least one variable:', int((res[qc] < .05).any(axis=1).sum()))
Rq = R[[c for c in R.columns if c.startswith('q_')]]; print('markers in both analyses for at least one variable:', int((((res[qc] < .05).to_numpy()) & ((Rq < .05).to_numpy())).any(axis=1).sum()))
