#!/usr/bin/env python3
"""Recounts from existing tables (no new fitting), revision of 2 Dec 2026.
(a) Null simulations: per experiment and setting, median and maximum of the screen, the tree test, the two-test rule,
    the robust permutation test (rp) and all three, summed over the four habitat variables per simulation.
    Experiment 1: results/null_summary.tsv (null_sim.py; 30 simulations at phylogenetic share 0, 0.5, 1).
    Experiment 2: results/rp_benchmark/sim_summary_all.tsv (rp_plant_sim.py; 10 simulations per share without planted
    families, nplant 0; planted runs report non-planted discoveries, column 'false').
(b) One Benjamini-Hochberg correction pooled over the four variables, for each test separately (p from the stored t with
    the tests' degrees of freedom; rp p as stored), compared with the per-variable correction of the paper.
(c) Co-occurrence of the three-test markers: Jaccard index of carrier-species sets; markers without a partner at
    J >= 0.3 and connected groups (single linkage at 0.3) of the three-test markers and of the stable subset.
Usage: null_recounts.py <results dir> <og_by_species.tsv.gz> <out prefix>
Command used: python3 null_recounts.py results <in>/og_by_species.tsv.gz results/nulls/recounts"""
import sys, gzip, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import t as tdist
from scipy.sparse.csgraph import connected_components
RES, OGS, OUT = sys.argv[1:4]; V = ['RS', 'RD', 'DS', 'km']; lines = []
def say(s): print(s); lines.append(s)
def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)
# (a)
n = pd.read_csv(f'{RES}/null_summary.tsv', sep='\t'); rows = []
for r in ['screen', 'tree', 'both']: n[r] = n[[f'{r}_{v}' for v in V]].sum(axis=1)
for lam, d in n.groupby('lam'):
    rows.append(dict(experiment='1 null_summary', nplant=0, lam=lam, sims=len(d), **{f'{r}_{s}': getattr(d[r], s)() for r in ['screen', 'tree', 'both'] for s in ['median', 'max']}))
b = pd.read_csv(f'{RES}/rp_benchmark/sim_summary_all.tsv', sep='\t')
z = b.groupby(['nplant', 'lam', 'sim', 'rule'])[['discoveries', 'false']].sum().reset_index()
for (npl, lam), d in z.groupby(['nplant', 'lam']):
    col = 'discoveries' if npl == 0 else 'false'; w = d.pivot(index='sim', columns='rule', values=col)
    rows.append(dict(experiment='2 rp_benchmark' + ('' if npl == 0 else ' (non-planted discoveries)'), nplant=npl, lam=lam, sims=len(w),
                     **{f'{r}_{s}': getattr(w[r], s)() for r in ['screen', 'tree', 'both', 'rp', 'rp_both'] for s in ['median', 'max']}))
A = pd.DataFrame(rows); A.to_csv(f'{OUT}_null_experiments.tsv', sep='\t', index=False)
say('(a) maxima, summed over variables per simulation; unique families not obtainable (per-family output was not kept)')
say(A.to_string(index=False))
# (b)
t = pd.read_csv(f'{RES}/habitat_tests_by_family.tsv.gz', sep='\t', low_memory=False).set_index('family')
rp = pd.read_csv(f'{RES}/rp_real.tsv.gz', sep='\t').set_index('og').reindex(t.index)
sdf = {'RS': 2495 - 294 - 4, 'RD': 2859 - 325 - 4, 'DS': 2108 - 254 - 4, 'km': 3582 - 398 - 4}       # species - strata - 3 covariates - 1
tdf = {'RS': 2475 - 4, 'RD': 2836 - 4, 'DS': 2088 - 4, 'km': 3559 - 4}                               # contrasts - 3 - 1
def calls(pool):
    out = {}
    for test, tc, df in [('screen', 't_{}', sdf), ('tree', 't_{}_tree', tdf), ('rp', None, None)]:
        P = []
        for v in V:
            if test == 'rp': p = rp['p_' + v].to_numpy(float)
            else: x = t[tc.format(v)].to_numpy(float); p = 2 * tdist.sf(np.abs(x), df[v])
            P.append(p)
        Q = [np.full(len(t), np.nan) for _ in V]
        if pool:
            allp = np.concatenate(P); ok = np.isfinite(allp); q = np.full(len(allp), np.nan); q[ok] = bh(allp[ok])
            for i in range(4): Q[i] = q[i * len(t):(i + 1) * len(t)]
        else:
            for i in range(4): ok = np.isfinite(P[i]); Q[i][ok] = bh(P[i][ok])
        out[test] = Q
    two = {}; three = {}
    for i, v in enumerate(V):
        s = np.sign(t['t_' + v].to_numpy(float))
        two[v] = (out['screen'][i] < .05) & (out['tree'][i] < .05) & (s == np.sign(t[f't_{v}_tree'].to_numpy(float)))
        three[v] = two[v] & (out['rp'][i] < .05) & (s == np.sign(rp['t_' + v].to_numpy(float)))
    return two, three
two0, three0 = calls(False); two1, three1 = calls(True)
pub = {v: t['habitat_marker_' + v].astype(bool).to_numpy() for v in V}
say('(b) per-variable correction recomputed from stored t (check against the published flags) and pooled correction')
for v in V: say(f'  {v}: two-test per-variable {two0[v].sum()} (published flags {pub[v].sum()}), pooled {two1[v].sum()}; three-test per-variable {three0[v].sum()}, pooled {three1[v].sum()}')
u = lambda d: np.any([d[v] for v in V], axis=0)
U0, U1, T0, T1, PB = u(two0), u(two1), u(three0), u(three1), u(pub)
say(f'  unique two-test: per-variable {U0.sum()} (published {PB.sum()}), pooled {U1.sum()}, pooled and published {(U1 & PB).sum()}')
say(f'  unique three-test: per-variable {T0.sum()}, pooled {T1.sum()}, pooled among the per-variable three-test set {(T1 & T0).sum()}')
say(f'  rows two-test: per-variable {sum(two0[v].sum() for v in V)}, pooled {sum(two1[v].sum() for v in V)}; rows three-test: per-variable {sum(three0[v].sum() for v in V)}, pooled {sum(three1[v].sum() for v in V)}')
# (c)
c = pd.read_csv(f'{RES}/habitat_marker_candidates.tsv.gz', sep='\t')
ok3 = (c.rp_q < .05) & (np.sign(c.rp_t) == np.sign(c.screen_t)); m3 = sorted(c.loc[ok3, 'family'].unique())
stab = sorted(c.loc[ok3 & (c.site_support >= 0.9), 'family'].unique())
say(f'(c) three-test markers {len(m3)} (unassigned {c.loc[ok3 & (c["class"] != "known function"), "family"].nunique()}); stable (site support >= 0.9) {len(stab)}')
want = set(m3); rows_, cols_, names, spi = [], [], [], {}
for l in gzip.open(OGS, 'rt'):
    og, dk, sps = l.rstrip('\n').split('\t')
    if og in want:
        for x in sps.split(','): rows_.append(spi.setdefault(x, len(spi))); cols_.append(len(names))
        names.append(og)
X = sp.csc_matrix((np.ones(len(rows_)), (rows_, cols_)), shape=(len(spi), len(names))); I = (X.T @ X).toarray(); dg = np.diag(I)
J = I / (dg[:, None] + dg[None, :] - I); np.fill_diagonal(J, 0); ni = {o: i for i, o in enumerate(names)}
grp_rows = []
for thr in (0.3, 0.5):
    for label, fams in (('three-test', m3), ('stable', stab)):
        ix = np.array([ni[f] for f in fams]); Js = J[np.ix_(ix, ix)]; A_ = sp.csr_matrix(Js >= thr)
        nc, lab = connected_components(A_, directed=False); sz = np.bincount(lab)
        say(f'  J >= {thr}, {label} ({len(fams)}): without a partner {int((~(Js >= thr).any(1)).sum())}; groups {nc} (of them single families {(sz == 1).sum()}, groups of 2 or more {(sz > 1).sum()}, largest {sz.max()})')
        if thr == 0.3: grp_rows += [dict(set=label, family=f, group=int(lab[i]), group_size=int(sz[lab[i]])) for i, f in enumerate(fams)]
pd.DataFrame(grp_rows).to_csv(f'{OUT}_cooccurrence_groups.tsv.gz', sep='\t', index=False)
open(f'{OUT}.txt', 'w').write('\n'.join(lines) + '\n')
