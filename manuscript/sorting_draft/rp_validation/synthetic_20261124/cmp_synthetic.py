#!/usr/bin/env python3
"""Python side of the synthetic check: robust_permutration.py on the bacterial tree of mini2/ (RS, 300 species, 200
families, no shrinkage, 1,000 null phenotypes) against the released R code (rep_cmp.R output), and against itself
with a second seed. Prints correlation of -log10 P and counts of P < 0.05.
Usage (2 Dec 2026): python3 cmp_synthetic.py CODE_DIR MINI2_DIR REP_R_TSV [--seeds 17,18]"""
import sys, argparse, numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument('code'); ap.add_argument('mini'); ap.add_argument('rep'); ap.add_argument('--seeds', default='17,18')
a = ap.parse_args(); sys.path.insert(0, a.code); import robust_permutration as rpm
T, P, X, ogs, mi, phylos = rpm.load_inputs(a.mini)
S = pd.read_csv(f'{a.mini}/se.tsv', sep='\t').set_index('mag')
R = pd.read_csv(a.rep, sep='\t', index_col=0).T; R.index = R.index.astype(str)
py = {}
for s in map(int, a.seeds.split(',')):
    r, _ = rpm.run_variable('RS', P, T, X, ogs, mi, phylos[:1], S.se_RS.to_dict(), False, 1000, 1, np.random.default_rng(s), lambda m: None)
    py[s] = r
lp = lambda x: -np.log10(np.maximum(np.asarray(x, float), 1e-300))
s0 = list(py)[0]; d = py[s0].join(R, how='inner')
print('families', len(d))
for s, r in py.items():
    d2 = r.join(R, how='inner')
    print(f'seed {s}: r(-log10 P, Python vs R) = {np.corrcoef(lp(d2.p_RS), lp(d2["p.value"]))[0, 1]:.3f}; P<0.05 Python {int((d2.p_RS < .05).sum())}, R {int((d2["p.value"] < .05).sum())}; planted og0-og9 max P Python {d2.loc[[f"og{i}" for i in range(10)], "p_RS"].max():.3g}, R {d2.loc[[f"og{i}" for i in range(10)], "p.value"].max():.3g}')
if len(py) > 1:
    s1 = list(py)[1]; print(f'seed {s0} vs {s1}: r(-log10 P) = {np.corrcoef(lp(py[s0].p_RS), lp(py[s1].loc[py[s0].index].p_RS))[0, 1]:.3f}')
