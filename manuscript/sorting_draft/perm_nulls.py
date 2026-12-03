#!/usr/bin/env python3
"""Permutation nulls of the two habitat tests, 100 per test and habitat variable (replaces the three permutations of
the screen and the single randomisation of the tree test in Table 1).

The two tests are reimplemented here exactly as in habitat_markers.py (options of the paper: --cov
completeness,contamination,size --cov-both) and tree_markers.py (default lambda grid), and the unpermuted run is checked
against the published counts (screen 3,919 / 4,816 / 2,423 / 2,642; tree 1,321 / 1,457 / 494 / 996; both 269 / 414 /
264 / 518; 1,307 unique families).

Nulls, per habitat variable, permutation i = 1..NPERM:
  screen_i     habitat permuted among the species of each taxonomic family (stratum), screen rerun. One generator,
               numpy default_rng(7), used in turn by the four variables (RS, RD, DS, km), NPERM permutations each; the
               loop is that of habitat_markers.py, so these counts equal the list printed by
               `habitat_markers.py ... --perm NPERM --splits 0` (its first three are the published ones).
  tree_i       as the null of tree_markers.py: the habitat contrasts (after removing covariate contrasts) get random
               signs and are shuffled; default_rng(5), used in turn by the four variables (the first draw for RS is the
               published one).
  joint_i      the tree test run on the habitat permuted within taxonomic families of screen_i (same permuted vector;
               lambda fixed at the value fitted to the real habitat). Within-family permutation keeps the differences
               between taxonomic families, so this is a null for the screen but not entirely for the tree test.
  agree_i      families significant (BH q < 0.05 within the variable) in screen_i and tree_i with the same sign
               (pairing by permutation index; the two nulls are independent).
  agree_joint_i  the same for screen_i and joint_i (one permuted habitat vector for both tests).
Output: OUT_by_permutation.tsv (one row per variable and permutation, plus perm 0 = real data) and OUT_check.txt.
Usage: perm_nulls.py IN OUT [--nperm 100]   (IN holds the six inputs; about 20 minutes on one core)
Command used (2 Dec 2026): python3 perm_nulls.py <in> perm_nulls --nperm 100"""
import sys, os, gzip, copy, argparse, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import t as tdist
from Bio import Phylo
ap = argparse.ArgumentParser(); ap.add_argument('d'); ap.add_argument('out'); ap.add_argument('--nperm', type=int, default=100)
a = ap.parse_args(); sys.setrecursionlimit(100000); NP = a.nperm
covs = ['completeness', 'contamination', 'size']
T = pd.read_csv(f'{a.d}/genome_traits.tsv', sep='\t', low_memory=False).set_index('mag')
T['size'] = np.log10(T['size_bp'] / (T['completeness'] / 100))
R = pd.read_csv(f'{a.d}/taxonomy_r232.tsv', sep='\t').set_index('genome').iloc[:, -1].str.split(';', expand=True)
ranks = ['domain', 'phylum', 'class', 'order', 'family', 'genus']
for i, k in enumerate(ranks): T[k] = R[i].str[3:].reindex(T.index).replace('', np.nan)
P = pd.read_csv(f'{a.d}/q4_species_pref.tsv', sep='\t').set_index('mag')
def stratum(r):
    for k in ranks[:ranks.index('family') + 1][::-1]:
        v = r[k]
        if isinstance(v, str) and v not in ('', 'NA'): return k[0] + '__' + v + ('' if k == 'family' else '|' + str(r.get('order', '')))
    return 'none'
T['stratum'] = T.apply(stratum, axis=1)
mags = list(T.index); mi = {m: i for i, m in enumerate(mags)}
rows, cols, ogs = [], [], []
for l in gzip.open(f'{a.d}/og_by_species.tsv.gz', 'rt'):
    og, d, sps = l.rstrip('\n').split('\t'); s = [mi[x] for x in sps.split(',') if x in mi]
    if len(s) < 20: continue
    rows += s; cols += [len(ogs)] * len(s); ogs.append(og)
X = sp.csc_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(mags), len(ogs))); Xr = X.tocsr()
def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)
def screen(y, g, C, Xs):                       # = test() of habitat_markers.py with --cov-both
    n = len(y); G = g.max() + 1; S = sp.csr_matrix((np.ones(n), (g, np.arange(n))), shape=(G, n)); ng = np.asarray(S.sum(1)).ravel()
    cen = lambda v: v - (S @ v / ng[:, None] if v.ndim > 1 else S @ v / ng)[g]
    yc = cen(y); Cc = cen(C); yc = yc - Cc @ np.linalg.lstsq(Cc, yc, rcond=None)[0]
    sx = np.asarray(Xs.sum(0)).ravel(); gs = sp.csr_matrix(S @ Xs); ssx = sx - np.asarray(gs.multiply(gs).T @ (1 / ng)).ravel()
    xy = np.asarray(Xs.T @ yc).ravel(); k = C.shape[1]
    CX = np.asarray(Xs.T @ Cc); M = np.linalg.inv(Cc.T @ Cc); ssx = ssx - np.einsum('ij,jk,ik->i', CX, M, CX)
    df = n - G - k - 1
    r = xy / np.sqrt(np.maximum(ssx, 1e-12) * (yc @ yc)); r = np.clip(r, -0.999999, 0.999999)
    return r * np.sqrt(df / (1 - r * r)), df, gs, ng
def contrasts(tree, keep):                     # = contrasts() of tree_markers.py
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
    rec(tree.root)
    M = np.zeros((len(C), len(tips)), dtype=np.float32)
    for i, row in enumerate(C): M[i, list(row.keys())] = list(row.values())
    return M, np.array(V), tips
def transform(tree, lam):                      # = transform() of tree_markers.py
    t = copy.deepcopy(tree)
    def rec(cl, depth):
        bl = cl.branch_length or 0.0
        if cl.is_terminal(): cl.branch_length = bl + (1 - lam) * depth; return
        if cl is not t.root: cl.branch_length = lam * bl
        for c in cl.clades: rec(c, depth + (bl if cl is not t.root else 0.0))
    rec(t.root, 0.0); return t
trees = [Phylo.read(f'{a.d}/{x}', 'newick') for x in ('bac120.tree', 'ar53.tree')]
rng_s = np.random.default_rng(7); rng_t = np.random.default_rng(5)
out = []; check = []; sig_real = {}; sig_agree = {}; sig_joint = {}
for key, col, ncol in [('RS', 'RS_all', 'RS_all_n'), ('RD', 'RD_all', 'RD_all_n'), ('DS', 'DS_all', 'DS_all_n'), ('km', 'km_all', 'km_all_nsite')]:
    ok = P[col].notna() & np.isfinite(P[col]) & (P[ncol] >= 10)
    sel = [m for m in P.index[ok] if m in mi and pd.notna(T.completeness[m]) and T.completeness[m] >= 0]
    idx = np.array([mi[m] for m in sel]); y = P.loc[sel, col].to_numpy(float); g = pd.factorize(T.loc[sel, 'stratum'])[0]
    C = T.loc[sel, covs].to_numpy(float); Xs = X[idx]; n_sp = np.asarray(Xs.sum(0)).ravel()
    t, df, gs, ng = screen(y, g, C, Xs)
    gsd = (gs > 0).astype(np.int8); full = gs.multiply(sp.csr_matrix(1 / ng[:, None])).tocsr(); full.data = (full.data > 0.999999).astype(np.int8)
    varies = np.asarray(gsd.sum(0)).ravel() - np.asarray(full.sum(0)).ravel(); keep = (n_sp >= 1) & (varies >= 3); kw = np.where(keep)[0]
    S_t = np.full((NP + 1, len(ogs)), np.nan, dtype=np.float32); S_t[0, kw] = t[kw]; Yp = [y]
    for i in range(NP):
        yp = y.copy()
        for gg in np.unique(g):
            w = np.where(g == gg)[0]; yp[w] = yp[rng_s.permutation(w)]
        Yp.append(yp); S_t[i + 1, kw] = screen(yp, g, C, Xs)[0][kw]
    S_sig = np.zeros((NP + 1, len(ogs)), bool)
    for i in range(NP + 1): S_sig[i, kw] = bh(2 * tdist.sf(np.abs(S_t[i, kw]), df)) < .05
    # tree test: lambda by maximum likelihood on the real habitat, as in tree_markers.py
    selset = set(m for m in P.index[ok] if m in mi and pd.notna(T.completeness[m])); best = None
    for lam in [float(x) for x in os.environ.get('TREE_LAMBDAS', '1.0,0.95,0.9,0.8,0.7,0.5,0.3').split(',')]:
        Ms, Vs, tips = [], [], []
        for tr in trees:
            M, V, tp = contrasts(transform(tr, lam), selset); Ms.append(M); Vs.append(V); tips.append(tp)
        yc = np.concatenate([M @ P.loc[tp, col].to_numpy(np.float32) for M, tp in zip(Ms, tips)])
        Cc = np.vstack([M @ T.loc[tp, covs].to_numpy(np.float32) for M, tp in zip(Ms, tips)])
        yr = yc - Cc @ np.linalg.lstsq(Cc, yc, rcond=None)[0]; V = np.concatenate(Vs); k = len(yr)
        ll = -0.5 * k * np.log(yr @ yr / k) - 0.5 * np.log(V).sum()
        if best is None or ll > best[0]: best = (ll, lam, Ms, tips, yr, Cc)
    ll, lam, Ms, tips, yr, Cc = best; k = len(yr); tdf = k - 3 - 1
    Q, _ = np.linalg.qr(Cc)
    pos = {m: i for i, m in enumerate(sel)}
    Ycols = [yr]
    for i in range(NP):                                                    # independent randomisations
        yy = yr * rng_t.choice([-1, 1], size=k); Ycols.append(yy[rng_t.permutation(k)])
    for i in range(NP):                                                    # tree test on the screen's permuted habitat
        yc = np.concatenate([M @ Yp[i + 1][[pos[m] for m in tp]].astype(np.float32) for M, tp in zip(Ms, tips)])
        Ycols.append(yc - Cc @ np.linalg.lstsq(Cc, yc, rcond=None)[0])
    Y = np.column_stack(Ycols).astype(np.float64); yy2 = (Y ** 2).sum(0)
    TT = np.full((Y.shape[1], len(ogs)), np.nan, dtype=np.float32)
    for c0 in range(0, len(kw), 4000):
        j = kw[c0:c0 + 4000]
        Xt = [Xr[[mi[m] for m in tp]][:, j].toarray() for tp in tips]; ncar = sum(x.sum(0) for x in Xt); ntip = sum(len(tp) for tp in tips)
        Xc = np.vstack([M @ x for M, x in zip(Ms, Xt)]).astype(np.float64)
        Xc -= Q @ (Q.T @ Xc); ss = (Xc ** 2).sum(0); bad = (ncar < 5) | (ntip - ncar < 5) | (ss < 1e-8)
        r = (Xc.T @ Y) / np.sqrt(np.maximum(ss, 1e-12)[:, None] * yy2[None, :]); r = np.clip(r, -0.999999, 0.999999)
        tt = r * np.sqrt(tdf / (1 - r * r)); tt[bad] = np.nan; TT[:, j] = tt.T
    ti = kw[np.isfinite(TT[0, kw])]
    T_sig = np.zeros(TT.shape, bool)
    for i in range(TT.shape[0]): T_sig[i, ti] = bh(2 * tdist.sf(np.abs(TT[i, ti]), tdf)) < .05
    same = lambda A, B: np.sign(A) == np.sign(B)
    both0 = S_sig[0] & T_sig[0] & same(S_t[0], TT[0]); sig_real[key] = both0
    check.append(f'{key}: species {len(sel)}, strata {g.max() + 1}, tested {len(kw)}, screen {S_sig[0].sum()}; tree lambda {lam}, contrasts {k}, tested {len(ti)}, tree {T_sig[0].sum()}; both {both0.sum()}')
    print(check[-1], flush=True)
    sig_agree[key] = []; sig_joint[key] = []
    for i in range(1, NP + 1):
        ag = S_sig[i] & T_sig[i] & same(S_t[i], TT[i]); aj = S_sig[i] & T_sig[NP + i] & same(S_t[i], TT[NP + i])
        sig_agree[key].append(ag); sig_joint[key].append(aj)
        out.append(dict(var=key, perm=i, screen=int(S_sig[i].sum()), tree=int(T_sig[i].sum()), joint_tree=int(T_sig[NP + i].sum()), agree=int(ag.sum()), agree_joint=int(aj.sum())))
    out.append(dict(var=key, perm=0, screen=int(S_sig[0].sum()), tree=int(T_sig[0].sum()), joint_tree=np.nan, agree=int(both0.sum()), agree_joint=np.nan))
D = pd.DataFrame(out).sort_values(['var', 'perm'])
for i in range(1, NP + 1):                                                 # unique families over the four variables
    D = pd.concat([D, pd.DataFrame([dict(var='unique', perm=i, agree=int(np.any([sig_agree[k][i - 1] for k in sig_agree], 0).sum()),
                                         agree_joint=int(np.any([sig_joint[k][i - 1] for k in sig_joint], 0).sum()))])])
u0 = int(np.any([sig_real[k] for k in sig_real], 0).sum()); check.append(f'unique families with both tests (real): {u0}')
D.to_csv(a.out + '_by_permutation.tsv', sep='\t', index=False)
open(a.out + '_check.txt', 'w').write('\n'.join(check) + '\n'); print(check[-1])
