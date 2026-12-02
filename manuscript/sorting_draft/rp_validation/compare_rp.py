#!/usr/bin/env python3
"""Compare the robust permutration runs on the family subset: Python (robust_permutration.py, two trees as in the
paper or the joined tree; robust_permutration_fixed.py) against the released R code (r_subset.R, joined tree), each
with two seeds so that implementation differences can be told from Monte Carlo noise.

A call is P <= the P cutoff of the paper for that habitat variable (the largest P with BH q < 0.05 over all tested
families in the published run, pcut.tsv); BH itself is not recomputed because the subset is not the whole family set.
A candidate marker keeps its robust-permutation support when its P is at or below the cutoff and its t has the sign
of the marker. Every one of the 1,295 candidate markers (1,453 family-variable pairs) is in the subset.

Usage (2 Dec 2026):
  compare_rp.py PREP_DIR OUT_DIR name=PATH [name=PATH ...]
  PREP_DIR  output of prep_subset.py (subset.tsv, pcut.tsv)
  name=PATH Python outputs (py_subset.py: t_<VAR>, p_<VAR>, nnull_<VAR>) or R outputs (r_subset.R, one file per
            variable; several paths for one name joined with commas). Names used: py2_s17 py2_s18 (two trees),
            pyj_s17 pyj_s18 (joined tree), pyfix_s17 (fixed copy, two trees), r_s1 r_s2 (R, joined tree).
R's normal_estimate_pval computes 2 * (1 - pnorm(z)), which is exactly 0 for z above about 8.3 (Python uses the
survival function); r_log10p_above_1e15 is the correlation over families with P > 1e-15 in both runs.
Writes OUT_DIR/per_family.tsv.gz, comparisons.tsv, markers.tsv and prints them."""
import sys, os, numpy as np, pandas as pd

prep, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
S = pd.read_csv(f'{prep}/subset.tsv', sep='\t', keep_default_na=False, na_values=[''])
pcut = pd.read_csv(f'{prep}/pcut.tsv', sep='\t').set_index('var').pcut
runs = {}
for arg in sys.argv[3:]:
    name, paths = arg.split('=', 1); parts = []
    for p in paths.split(','):
        d = pd.read_csv(p, sep='\t')
        if 'var' in d.columns:                                  # R: og, var, t, p
            parts.append(d[['og', 'var', 't', 'p']])
        else:                                                   # Python: wide
            d = d.set_index('og')
            for v in ['RS', 'RD', 'DS', 'km']:
                if f'p_{v}' in d: parts.append(pd.DataFrame({'og': d.index, 'var': v, 't': d[f't_{v}'].to_numpy(), 'p': d[f'p_{v}'].to_numpy()}))
    runs[name] = pd.concat(parts).set_index(['og', 'var'])
D = S.set_index(['og', 'var'])
for name, r in runs.items():
    D[f't_{name}'] = r.t.reindex(D.index); D[f'p_{name}'] = r.p.reindex(D.index)
D['pcut'] = [pcut[v] for v in D.index.get_level_values('var')]
D.reset_index().to_csv(f'{out}/per_family.tsv.gz', sep='\t', index=False, float_format='%.6g')

lp = lambda x: -np.log10(np.clip(x.astype(float), 1e-300, None))
band = D.stratum == 'band'
pairs = [('py2_s17', 'paper', 'reproduction of the published run (two trees, seed 17)'),
         ('py2_s17', 'py2_s18', 'Python two trees: seed 17 vs 18 (Monte Carlo noise of the paper)'),
         ('pyj_s17', 'pyj_s18', 'Python joined tree: seed 17 vs 18 (noise)'),
         ('r_s1', 'r_s2', 'R joined tree: seed 1 vs 2 (noise)'),
         ('pyj_s17', 'r_s1', 'implementation: Python vs R, joined tree (seed 17 vs 1)'),
         ('pyj_s18', 'r_s2', 'implementation: Python vs R, joined tree (seed 18 vs 2)'),
         ('py2_s17', 'pyj_s17', 'design: two trees vs joined tree (Python, seed 17)'),
         ('paper', 'r_s1', 'paper vs R (two trees seed 17 vs joined tree seed 1)'),
         ('paper', 'r_s2', 'paper vs R (two trees seed 17 vs joined tree seed 2)'),
         ('paper', 'pyfix_s17', 'paper vs fixed copy (duplicate species removed; seed 17)')]
D['t_paper'] = D.t_paper; D['p_paper'] = D.p_paper
rows = []
for a, b, lab in pairs:
    if f'p_{a}' not in D or f'p_{b}' not in D: continue
    for scope, m in [('all', np.ones(len(D), bool)), ('band q 0.01-0.2', band.to_numpy())] + [(v, (D.index.get_level_values('var') == v)) for v in ['RS', 'RD', 'DS', 'km']]:
        x = D[m]; ok = x[f'p_{a}'].notna() & x[f'p_{b}'].notna(); x = x[ok]
        ca = (x[f'p_{a}'] <= x.pcut) ; cb = (x[f'p_{b}'] <= x.pcut)
        sa = ca & (np.sign(x[f't_{a}']) == np.sign(x[f't_{b}']))
        rows.append(dict(comparison=lab, a=a, b=b, scope=scope, families=len(x),
                         r_t=round(np.corrcoef(x[f't_{a}'], x[f't_{b}'])[0, 1], 4),
                         r_log10p=round(np.corrcoef(lp(x[f'p_{a}']), lp(x[f'p_{b}']))[0, 1], 4),
                         r_log10p_above_1e15=round(np.corrcoef(lp(x[f'p_{a}'][m15 := (x[f'p_{a}'] > 1e-15) & (x[f'p_{b}'] > 1e-15)]), lp(x[f'p_{b}'][m15]))[0, 1], 4),
                         calls_a=int(ca.sum()), calls_b=int(cb.sum()), agree=round(float((ca == cb).mean()), 4),
                         called_by_both=int((ca & cb).sum()), only_a=int((ca & ~cb).sum()), only_b=int((~ca & cb).sum())))
C = pd.DataFrame(rows); C.to_csv(f'{out}/comparisons.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 20)
print(C[C.scope.isin(['all', 'band q 0.01-0.2'])].drop(columns=['comparison']).to_string(index=False))

# candidate markers
M = D[D.marker.astype(bool)].copy(); sgn = np.where(M.marker_dir == '+', 1, -1)
mrows = []
for name in ['paper'] + [n for n in runs if n != 'paper']:
    if f'p_{name}' not in M: continue
    keep = (M[f'p_{name}'] <= M.pcut) & (np.sign(M[f't_{name}']) == sgn)
    M[f'keep_{name}'] = keep
    fam = keep.groupby(level='og').any()
    mrows.append(dict(run=name, pairs_supported=int(keep.sum()), families_supported=int(fam.sum()),
                      **{f'pairs_{v}': int(keep[M.index.get_level_values('var') == v].sum()) for v in ['RS', 'RD', 'DS', 'km']}))
base = M['keep_paper']; basefam = base.groupby(level='og').any()
for r in mrows:
    n = r['run']
    if n == 'paper': continue
    k = M[f'keep_{n}']; kf = k.groupby(level='og').any()
    r.update(paper_pairs_kept=int((k & base).sum()), paper_families_kept=int((kf & basefam).sum()),
             new_pairs=int((k & ~base).sum()), new_families=int((kf & ~basefam).sum()))
if 'keep_r_s1' in M and 'keep_r_s2' in M:
    k = M.keep_r_s1 & M.keep_r_s2; kf = k.groupby(level='og').any(); ke = (M.keep_r_s1 | M.keep_r_s2).groupby(level='og').any()
    mrows.append(dict(run='r_s1_and_s2', pairs_supported=int(k.sum()), families_supported=int(kf.sum()),
                      paper_families_kept=int((kf & basefam).sum())))
    mrows.append(dict(run='r_s1_or_s2', pairs_supported=int((M.keep_r_s1 | M.keep_r_s2).sum()), families_supported=int(ke.sum()),
                      paper_families_kept=int((ke & basefam).sum())))
MM = pd.DataFrame(mrows); MM.to_csv(f'{out}/markers.tsv', sep='\t', index=False)
print(MM.to_string(index=False))
