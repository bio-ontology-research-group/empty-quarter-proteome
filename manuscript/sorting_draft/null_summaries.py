#!/usr/bin/env python3
"""Summaries of the null runs of 2 Dec 2026 (results/nulls/).
  habsim   null_sim.py at phylogenetic share 0.9 and 0.95, 30 simulations each (run with --keep-markers)
  genesim  gene_null_sim.py at heritability 1.0, 0.9 and 0.8
  perm     perm_nulls.py, 100 permutations
Usage: null_summaries.py <habsim dir> <genesim dir> <perm prefix> <out dir>
Command used: python3 null_summaries.py habsim genesim perm/perm_nulls results/nulls
Writes habitat_null_by_simulation.tsv, habitat_null_summary.tsv, gene_null_by_run.tsv, gene_null_summary.tsv,
permutation_null_summary.tsv (and copies the per-permutation table) and prints the summaries."""
import sys, glob, os, shutil, numpy as np, pandas as pd
HS, GS, PP, OUT = sys.argv[1:5]; V = ['RS', 'RD', 'DS', 'km']; os.makedirs(OUT, exist_ok=True)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
# habitat-side null at 0.9 / 0.95
rows = []
for d in sorted(glob.glob(f'{HS}/l*_s*')):
    s = pd.read_csv(f'{d}/summary.tsv', sep='\t').iloc[0].to_dict()
    mk = pd.read_csv(f'{d}/markers.tsv', sep='\t') if os.path.exists(f'{d}/markers.tsv') else None
    for r in ['screen', 'tree', 'both']: s[r] = sum(s[f'{r}_{v}'] for v in V)
    s['both_unique'] = mk.og.nunique() if mk is not None else np.nan
    rows.append(s)
H = pd.DataFrame(rows).sort_values(['lam', 'sim']); H.to_csv(f'{OUT}/habitat_null_by_simulation.tsv', sep='\t', index=False)
cols = ['screen', 'tree', 'both', 'both_unique'] + [f'both_{v}' for v in V]
HSum = H.groupby('lam')[cols].agg(['median', 'max']); HSum.insert(0, ('sims', ''), H.groupby('lam').size())
HSum.columns = ['_'.join(c).strip('_') for c in HSum.columns]; HSum.reset_index().to_csv(f'{OUT}/habitat_null_summary.tsv', sep='\t', index=False)
print('Habitat simulated on the tree (null_sim.py), sums over the four variables:'); print(HSum.to_string())
# gene-side null
G = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{GS}/h*_r*/summary.tsv'))])
G.to_csv(f'{OUT}/gene_null_by_run.tsv', sep='\t', index=False)
gm = []
for f in sorted(glob.glob(f'{GS}/h*_r*/markers.tsv')):
    m = pd.read_csv(f, sep='\t'); h, r = os.path.basename(os.path.dirname(f))[1:].split('_r')
    gm.append(dict(h2=float(h), run=int(r), unique_all=m[m.bh == 'all'].og.nunique(), unique_matched=m[m.bh == 'matched'].og.nunique()))
GM = pd.DataFrame(gm)
out = []
for h2, d in G.groupby('h2'):
    tot = d.groupby('run')[['screen', 'tree', 'both', 'matched_screen', 'matched_tree', 'matched_both']].sum()
    row = dict(h2=h2, runs=d.run.nunique())
    for v in V:
        x = d[d['var'] == v]
        row[f'tested_{v}'] = int(x.tested_screen.median()); row[f'matched_both_{v}'] = f'{x.matched_both.median():g} ({x.matched_both.min()}-{x.matched_both.max()})'
        row[f'matched_screen_{v}'] = f'{x.matched_screen.median():g} ({x.matched_screen.min()}-{x.matched_screen.max()})'
    for c in ['matched_screen', 'matched_tree', 'matched_both', 'both']: row[c + '_total'] = f'{tot[c].median():g} ({tot[c].min()}-{tot[c].max()})'
    g = GM[GM.h2 == h2]; row['unique_matched'] = f'{g.unique_matched.median():g} ({g.unique_matched.min()}-{g.unique_matched.max()})'
    out.append(row)
GSum = pd.DataFrame(out); GSum.to_csv(f'{OUT}/gene_null_summary.tsv', sep='\t', index=False)
print('\nGene families simulated on the trees, tested against the observed habitat (median (range) over runs):'); print(GSum.T.to_string())
# permutation nulls
P = pd.read_csv(PP + '_by_permutation.tsv', sep='\t'); shutil.copy(PP + '_by_permutation.tsv', f'{OUT}/permutation_null_by_permutation.tsv')
shutil.copy(PP + '_check.txt', f'{OUT}/permutation_null_check.txt')
p = P[P.perm > 0]; rows = []
for v in V + ['unique']:
    x = p[p['var'] == v]; r = dict(var=v, perms=len(x))
    for c in ['screen', 'tree', 'joint_tree', 'agree', 'agree_joint']:
        if x[c].notna().any(): r[c + '_median'] = x[c].median(); r[c + '_max'] = x[c].max(); r[c + '_n_nonzero'] = int((x[c] > 0).sum())
    rows.append(r)
tot = p[p['var'] != 'unique'].groupby('perm')[['screen', 'tree', 'joint_tree', 'agree', 'agree_joint']].sum()
rows.append(dict(var='sum', perms=len(tot), **{f'{c}_median': tot[c].median() for c in tot}, **{f'{c}_max': tot[c].max() for c in tot}, **{f'{c}_n_nonzero': int((tot[c] > 0).sum()) for c in tot}))
PSum = pd.DataFrame(rows); PSum.to_csv(f'{OUT}/permutation_null_summary.tsv', sep='\t', index=False)
print('\nPermutation nulls:'); print(PSum.to_string(index=False))
