#!/usr/bin/env python3
"""Collect the site-resampling draws. Usage: collect.py OUT. Writes siteboot_by_family.tsv.gz and prints a summary."""
import sys, glob, os, numpy as np, pandas as pd
OUT = sys.argv[1]; K = ['RS', 'RD', 'DS', 'km']
def load(d):
    m = pd.read_csv(f'{OUT}/d{d:03d}/main.tsv.gz', sep='\t').set_index('og'); t = pd.read_csv(f'{OUT}/d{d:03d}/tree.tsv.gz', sep='\t', index_col=0)
    return m, t.reindex(m.index)
m0, t0 = load(0); res = pd.DataFrame(index=m0.index)
def sets(m, t):
    S = {}
    for k in K:
        S[k, 'main'] = (m['q_' + k] < .05).to_numpy(); S[k, 'tree'] = (t['q_' + k] < .05).to_numpy()
        S[k, 'both'] = S[k, 'main'] & S[k, 'tree'] & (np.sign(m['t_' + k]) == np.sign(t['t_' + k])).to_numpy()
    return S
S0 = sets(m0, t0)
print('all sites (draw 0): ' + '; '.join(f'{k} main {S0[k,"main"].sum()} tree {S0[k,"tree"].sum()} both {S0[k,"both"].sum()}' for k in K))
for a in ['main', 'tree', 'both']: print(f'  any variable, {a}: {np.any([S0[k, a] for k in K], 0).sum()}')
for name, rngd in [('sites with replacement', range(1, 101)), ('blocks of six sites', range(101, 201))]:
    ds = [d for d in rngd if os.path.exists(f'{OUT}/d{d:03d}/tree.tsv.gz')]
    if len(ds) != 100: raise ValueError(f'{name}: expected 100 complete draws, found {len(ds)}')
    cnt = {(k, a): [] for k in K for a in ['main', 'tree', 'both']}; anyc = {a: [] for a in ['main', 'tree', 'both']}
    keep = {(k, a): np.zeros(len(m0)) for k in K for a in ['main', 'tree', 'both']}; sgn = {(k, a): np.zeros(len(m0)) for k in K for a in ['main', 'tree']}
    cors = {k: [] for k in K}
    for d in ds:
        m, t = load(d); S = sets(m, t)
        for k in K:
            for a in ['main', 'tree', 'both']:
                cnt[k, a].append(S[k, a].sum()); keep[k, a] += S[k, a] & (np.sign(m['t_' + k]) == np.sign(m0['t_' + k])).to_numpy()
            sgn[k, 'main'] += (np.sign(m['t_' + k]) == np.sign(m0['t_' + k])).to_numpy(); sgn[k, 'tree'] += (np.sign(t['t_' + k]) == np.sign(t0['t_' + k])).to_numpy()
            ok = m['t_' + k].notna() & m0['t_' + k].notna(); cors[k].append(np.corrcoef(m.loc[ok, 't_' + k], m0.loc[ok, 't_' + k])[0, 1])
        for a in anyc: anyc[a].append(np.any([S[k, a] for k in K], 0).sum())
    n = len(ds); tag = 'site' if name.startswith('sites') else 'block'
    print(f'\n== {name}: {n} draws')
    for k in K:
        line = f'  {k}: correlation of t with all-site analysis median {np.median(cors[k]):.3f};'
        for a in ['main', 'tree', 'both']:
            c = np.array(cnt[k, a]); o = S0[k, a]; f = keep[k, a][o] / n
            line += f' {a}: markers per draw {int(np.percentile(c, 2.5))}-{int(np.percentile(c, 97.5))} (median {int(np.median(c))}); of {o.sum()} all-site markers, marker in >=90% of draws {(f >= .9).sum()}, >=50% {(f >= .5).sum()};'
            res[f'{tag}_{a}_{k}'] = np.where(o, keep[k, a] / n, np.nan)
        for a in ['main', 'tree']:
            o = S0[k, a]; line += f' {a} same direction in every draw {(sgn[k, a][o] == n).sum()} of {o.sum()};'
        print(line)
    for a in anyc: print(f'  any variable, {a}: {int(np.percentile(anyc[a], 2.5))}-{int(np.percentile(anyc[a], 97.5))} (median {int(np.median(anyc[a]))})')
    for a in ['main', 'both']:
        o = np.any([S0[k, a] for k in K], 0); f = np.nanmax(np.array([np.where(S0[k, a], keep[k, a] / n, np.nan) for k in K]), 0) if o.sum() else None
        print(f'  families that are an all-site {a} marker of some variable: {o.sum()}; marker of the same variable in >=90% of draws: {(np.nan_to_num(f) >= .9).sum()}; in >=50%: {(np.nan_to_num(f) >= .5).sum()}')
for d, lab in [(301, 'pseudocount 1e-5'), (302, 'pseudocount 1e-7'), (303, 'detected in both compartments'), (311, 'without campaign 1'), (312, 'without campaign 2'), (313, 'without campaign 3'), (314, 'without campaign 4'), (315, 'without campaign 5')]:
    if not os.path.exists(f'{OUT}/d{d:03d}/tree.tsv.gz'): continue
    m, t = load(d); S = sets(m, t); line = f'\n== {lab}:'
    for k in K:
        o = S0[k, 'main'] & m['t_' + k].notna().to_numpy(); same = (np.sign(m['t_' + k]) == np.sign(m0['t_' + k])).to_numpy()
        ok = m['t_' + k].notna() & m0['t_' + k].notna()
        line += f' {k}: main {S[k,"main"].sum()}, tree {S[k,"tree"].sum()}, both {S[k,"both"].sum()}; all-site main markers still markers {(S[k,"main"] & S0[k,"main"] & same).sum()} of {S0[k,"main"].sum()}, same direction {same[o].mean():.3f}, r(t) {np.corrcoef(m.loc[ok, "t_" + k], m0.loc[ok, "t_" + k])[0, 1]:.3f};'
    print(line + f' any variable: main {np.any([S[k, "main"] for k in K], 0).sum()}, both {np.any([S[k, "both"] for k in K], 0).sum()}')
res.to_csv(f'{OUT}/siteboot_by_family.tsv.gz', sep='\t', float_format='%.3g')
