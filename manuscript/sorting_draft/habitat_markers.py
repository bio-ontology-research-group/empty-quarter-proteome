#!/usr/bin/env python3
"""Association of protein families with the habitat preference of their carrier species.
Usage: habitat_markers.py <dir with og_by_species.tsv.gz, q4_species_pref.tsv, genome_traits.tsv, taxonomy_r232.tsv> <out prefix>
       [--stratum family|genus] [--cov completeness[,size,contamination]] [--cov-both] [--min-compl X]
       [--exclude file with genome ids] [--perm N] [--splits N] [--seed N]
Command used in the paper (screen of Table 1; 3,919 / 4,816 / 2,423 / 2,642 families, 10,489 for at least one variable):
    python3 habitat_markers.py <input dir> <out> --cov completeness,contamination,size --cov-both --perm 3 --splits 0
i.e. completeness, contamination and log estimated genome size as covariates, removed from both the habitat variable
and family presence (--cov-both). The defaults (--cov completeness, without --cov-both) do NOT reproduce the paper.
The GTDB R232 classification (taxonomy_r232.tsv in the input directory) defines the strata and is required.
Species with a preference from at least ten sites are used. Presence of a
family and the habitat variable are centred within the stratum (GTDB family or genus; species without the rank are
grouped by the next higher rank). Covariates, centred in the same way, are regressed out of the habitat variable and,
with --cov-both, out of family presence as well. t statistic of the partial correlation; Benjamini-Hochberg within
each habitat variable; permutation of the habitat variable within strata (one random generator seeded with --seed,
default 7, used in turn by the permutations and splits of the four variables); replication of direction between two
random groups of strata."""
import sys, gzip, argparse, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import t as tdist
ap = argparse.ArgumentParser(); ap.add_argument('d'); ap.add_argument('out'); ap.add_argument('--stratum', default='family')
ap.add_argument('--cov', default='completeness'); ap.add_argument('--cov-both', action='store_true'); ap.add_argument('--min-compl', type=float, default=0)
ap.add_argument('--exclude'); ap.add_argument('--splits', type=int, default=1); ap.add_argument('--min-carriers', type=int, default=1); ap.add_argument('--perm', type=int, default=1); ap.add_argument('--seed', type=int, default=7); ap.add_argument('--boot', type=int, default=0)
a = ap.parse_args()
T = pd.read_csv(f'{a.d}/genome_traits.tsv', sep='\t', low_memory=False).set_index('mag')
T['size'] = np.log10(T['size_bp'] / (T['completeness'] / 100))            # estimated genome size
import os
if not os.path.exists(f'{a.d}/taxonomy_r232.tsv'):                          # canonical GTDB R232 classification, required
    sys.exit(f'habitat_markers.py: {a.d}/taxonomy_r232.tsv not found; the strata must come from the GTDB R232 classification')
R = pd.read_csv(f'{a.d}/taxonomy_r232.tsv', sep='\t').set_index('genome').iloc[:, -1].str.split(';', expand=True)
for i, k in enumerate(['domain', 'phylum', 'class', 'order', 'family', 'genus']): T[k] = R[i].str[3:].reindex(T.index).replace('', np.nan)
P = pd.read_csv(f'{a.d}/q4_species_pref.tsv', sep='\t').set_index('mag')
ranks = ['domain', 'phylum', 'class', 'order', 'family', 'genus']
def stratum(r):
    for k in ranks[:ranks.index(a.stratum) + 1][::-1]:
        v = r[k]
        if isinstance(v, str) and v not in ('', 'NA'): return k[0] + '__' + v + ('' if k == a.stratum else '|' + str(r.get('order', '')))
    return 'none'
T['stratum'] = T.apply(stratum, axis=1)
mags = list(T.index); mi = {m: i for i, m in enumerate(mags)}
rows, cols, ogs, dark = [], [], [], []
for l in gzip.open(f'{a.d}/og_by_species.tsv.gz', 'rt'):
    og, d, sps = l.rstrip('\n').split('\t'); s = [mi[x] for x in sps.split(',') if x in mi]
    if len(s) < 20: continue
    rows += s; cols += [len(ogs)] * len(s); ogs.append(og); dark.append(d in ('1', 'True'))
X = sp.csc_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(mags), len(ogs))); dark = np.array(dark)
print('families in >=20 species:', len(ogs), 'sequence-dark:', dark.sum(), flush=True)
excl = set(x.strip() for x in open(a.exclude)) if a.exclude else set()
covs = [c for c in a.cov.split(',') if c]
def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)
def test(y, g, C, Xs):
    """y habitat, g stratum codes, C covariates (n x k), Xs sparse presence. Returns t, df mask."""
    n = len(y); G = g.max() + 1; S = sp.csr_matrix((np.ones(n), (g, np.arange(n))), shape=(G, n)); ng = np.asarray(S.sum(1)).ravel()
    cen = lambda v: v - (S @ v / ng[:, None] if v.ndim > 1 else S @ v / ng)[g]
    yc = cen(y); Cc = cen(C) if C.shape[1] else C
    if C.shape[1]: yc = yc - Cc @ np.linalg.lstsq(Cc, yc, rcond=None)[0]
    sx = np.asarray(Xs.sum(0)).ravel(); gs = S @ Xs                                    # per-stratum carrier counts
    gs = sp.csr_matrix(gs); ssx = sx - np.asarray(gs.multiply(gs).T @ (1 / ng)).ravel()     # ||x centred||^2
    nvar = np.asarray(((gs > 0).multiply(gs < sp.csr_matrix(np.broadcast_to(ng[:, None], gs.shape)))).sum(0)).ravel() if False else None
    xy = np.asarray(Xs.T @ yc).ravel(); k = C.shape[1]
    if a.cov_both and k:
        CX = np.asarray(Xs.T @ Cc); M = np.linalg.inv(Cc.T @ Cc); ssx = ssx - np.einsum('ij,jk,ik->i', CX, M, CX)
    df = n - G - k - (k if a.cov_both else 0) * 0 - 1
    r = xy / np.sqrt(np.maximum(ssx, 1e-12) * (yc @ yc)); r = np.clip(r, -0.999999, 0.999999)
    return r * np.sqrt(df / (1 - r * r)), df, gs, ng
res = pd.DataFrame({'og': ogs, 'dark': dark}); rng = np.random.default_rng(a.seed); boot = {}
for key, col, ncol, nm in [('RS', 'RS_all', 'RS_all_n', 'root-adjacent vs surface'), ('RD', 'RD_all', 'RD_all_n', 'root-adjacent vs subsurface'),
                           ('DS', 'DS_all', 'DS_all_n', 'subsurface vs surface'), ('km', 'km_all', 'km_all_nsite', 'position along transect')]:
    ok = P[col].notna() & np.isfinite(P[col]) & (P[ncol] >= 10)
    sel = [m for m in P.index[ok] if m in mi and m not in excl and pd.notna(T.completeness[m]) and T.completeness[m] >= a.min_compl]
    idx = np.array([mi[m] for m in sel]); y = P.loc[sel, col].to_numpy(float); g = pd.factorize(T.loc[sel, 'stratum'])[0]
    C = T.loc[sel, covs].to_numpy(float) if covs else np.zeros((len(sel), 0)); Xs = X[idx]
    n_sp = np.asarray(Xs.sum(0)).ravel()
    t, df, gs, ng = test(y, g, C, Xs)
    gsd = (gs > 0).astype(np.int8); full = gs.multiply(sp.csr_matrix(1 / ng[:, None])).tocsr(); full.data = (full.data > 0.999999).astype(np.int8)
    varies = np.asarray(gsd.sum(0)).ravel() - np.asarray(full.sum(0)).ravel()            # strata in which the family varies
    keep = (n_sp >= a.min_carriers) & (varies >= 3)
    p = 2 * tdist.sf(np.abs(t[keep]), df); q = bh(p); sig = q < 0.05
    perm = []
    for _ in range(a.perm):
        yp = y.copy()
        for gg in np.unique(g):
            w = np.where(g == gg)[0]; yp[w] = yp[rng.permutation(w)]
        tp = test(yp, g, C, Xs)[0][keep]; perm.append(int((bh(2 * tdist.sf(np.abs(tp), df)) < 0.05).sum()))
    # replication of direction between two random groups of strata, repeated over random assignments
    sames, rep2s, ns = [], [], []
    for _ in range(a.splits):
        grp = rng.permutation(g.max() + 1) % 2; h = grp[g]; tt = []
        for b in (0, 1):
            w = np.where(h == b)[0]; tb = test(y[w], pd.factorize(g[w])[0], C[w], Xs[w])[0]; nb = np.asarray(Xs[w].sum(0)).ravel(); tb[nb < 10] = np.nan; tt.append(tb)
        both = keep & np.isfinite(tt[0]) & np.isfinite(tt[1]); strong = both & (np.abs(tt[0]) > 4)
        if strong.sum():
            ss = np.sign(tt[0][strong]) == np.sign(tt[1][strong]); sames.append(ss.mean()); rep2s.append((ss & (np.abs(tt[1][strong]) > 2)).mean()); ns.append(int(strong.sum()))
    strong_n = int(np.median(ns)) if ns else 0; same = float(np.mean(sames)) if sames else float('nan'); rep2 = float(np.mean(rep2s)) if rep2s else float('nan')
    lo, hi = (float(np.min(sames)), float(np.max(sames))) if sames else (float('nan'), float('nan'))
    tk = t[keep]
    sub_line = ''
    if a.boot:                                                # stability: leave out a random tenth of the strata, a.boot times
        nb = []; byg = [np.where(g == k)[0] for k in range(g.max() + 1)]; same_n = np.zeros(int(sig.sum())); sig_n = np.zeros(int(sig.sum()))
        for _ in range(a.boot):
            pick = rng.permutation(len(byg))[:int(round(0.9 * len(byg)))]; w = np.concatenate([byg[k] for k in pick]); gb = np.concatenate([np.full(len(byg[k]), i) for i, k in enumerate(pick)])
            tb = test(y[w], gb, C[w], Xs[w])[0][keep]; dfb = len(w) - len(pick) - C.shape[1] - 1
            ok_b = np.isfinite(tb); pb = np.ones(len(tb)); pb[ok_b] = 2 * tdist.sf(np.abs(tb[ok_b]), dfb); qb = bh(pb); nb.append(int((qb < 0.05).sum()))
            same_n += (np.sign(np.nan_to_num(tb[sig])) == np.sign(tk[sig])); sig_n += (qb[sig] < 0.05) & (np.sign(np.nan_to_num(tb[sig])) == np.sign(tk[sig]))
        sub_line = f'   leaving out a tenth of the strata ({a.boot} draws): markers {int(np.percentile(nb, 2.5))} to {int(np.percentile(nb, 97.5))} (median {int(np.median(nb))}); original markers with the same direction in every draw {int((same_n == a.boot).sum())} of {int(sig.sum())}; still significant in at least 90% of draws {int((sig_n / a.boot >= .9).sum())}'
        stab = np.full(len(ogs), np.nan); stab[np.where(keep)[0][sig]] = sig_n / a.boot; res['stab_' + key] = stab
    print(f'== {nm}: species {len(sel)}, strata {g.max()+1}, families tested {keep.sum()} (dark {int(dark[keep].sum())})')
    print(f'   markers at 5% FDR: {int(sig.sum())} (permuted: {perm}); positive {int((sig & (tk > 0)).sum())}, negative {int((sig & (tk < 0)).sum())}; dark markers {int((sig & dark[keep]).sum())}')
    if sub_line: print(sub_line)
    print(f'   replication over {a.splits} random splits: strong in group 1 (median) {strong_n}, same sign in group 2 {same:.2f} (range {lo:.2f} to {hi:.2f}), same sign and |t|>2 {rep2:.2f}', flush=True)
    res['t_' + key] = np.where(keep, t, np.nan); qq = np.full(len(ogs), np.nan); qq[keep] = q; res['q_' + key] = qq
res.to_csv(a.out + '.tsv.gz', sep='\t', index=False, float_format='%.4g')
qc = [c for c in res.columns if c.startswith('q_')]; print('families that are a marker of at least one variable:', int((res[qc] < 0.05).any(axis=1).sum()))
