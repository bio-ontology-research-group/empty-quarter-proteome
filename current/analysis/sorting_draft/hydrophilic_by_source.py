#!/usr/bin/env python3
"""Hydrophilic, glycine-rich proteins in hot-desert against other soil genomes within taxonomic families (model of
hydrophilic_within_lineage.py), with uncertainty from the source studies and sampling locations of the genomes:
bootstrap over studies, bootstrap over locations (coordinates rounded to 0.1 degree), and each study left out."""
import sys
from pathlib import Path
import pandas as pd, numpy as np
D = pd.read_csv(sys.argv[1], sep='\t', low_memory=False)
if len(sys.argv)>2:
    excluded=set(Path(sys.argv[2]).read_text().split())
    D=D[~D.genome.isin(excluded)].copy()
S = D[D.set.isin(['eq_soil', 'spire_hot_desert_soil', 'spire_cold_soil_polar', 'spire_other_soil']) & (D.n_proteins >= 500)].copy()
S['desert'] = S.set.isin(['eq_soil', 'spire_hot_desert_soil']).astype(float)
S['y'] = np.log((S.n_hydrophilic_gly + .5) / (S.n_proteins - S.n_hydrophilic_gly + .5)); S['gc'] = S.gc_pct / 100; S['gc2'] = S.gc ** 2; S['ls'] = np.log10(S.size_bp)
S['study'] = S.study.fillna('').astype(str); S.loc[S.set == 'eq_soil', 'study'] = 'this study'
S['loc'] = np.where(S.set == 'eq_soil', 'this study', S.lat.round(1).astype(str) + ',' + S.lon.round(1).astype(str)); S.loc[(S.set != 'eq_soil') & S.lat.isna(), 'loc'] = 'study:' + S.study
covs = ['gc', 'gc2', 'ls']
def est(Z, rank='family'):
    Z = Z.dropna(subset=[rank] + covs + ['y']); g = Z.groupby(rank).desert.agg(['sum', 'size']); ok = g.index[(g['sum'] > 0) & (g['sum'] < g['size'])]; Z = Z[Z[rank].isin(ok)]
    c = lambda v: v - v.groupby(Z[rank].values).transform('mean')
    M = np.column_stack([c(Z[k]) for k in ['desert'] + covs]); return np.linalg.lstsq(M, c(Z.y).values, rcond=None)[0][0], len(Z), len(ok)
for lab, X in [('all hot-desert genomes', S), ('public genomes only', S[S.set != 'eq_soil'])]:
    b0, n, nf = est(X); print(f'\n== {lab}: genomes {n} in {nf} families; odds multiplier {np.exp(b0):.3f}')
    print('   studies:', X.groupby('desert').study.nunique().to_dict(), '; locations:', X.groupby('desert')['loc'].nunique().to_dict(), '; genomes:', X.groupby('desert').size().to_dict())
    print('   largest hot-desert studies:', X[X.desert == 1].study.value_counts().head(6).to_dict())
    rng = np.random.default_rng(5)
    for unit in ['study', 'loc']:
        grp = {k: v for k, v in X.groupby(unit)}; keys = list(grp); bs = []
        for _ in range(1000):
            pick = rng.choice(len(keys), len(keys)); Z = pd.concat([grp[keys[i]] for i in pick])
            if Z.desert.nunique() < 2: continue
            bs.append(est(Z)[0])
        print(f'   bootstrap over {unit} ({len(keys)} units): {np.exp(np.percentile(bs, 2.5)):.2f} to {np.exp(np.percentile(bs, 97.5)):.2f}')
    lo = []
    for s in X[X.desert == 1].study.unique():
        if (X.study == s).sum() >= 20: lo.append((np.exp(est(X[X.study != s])[0]), s, int((X.study == s).sum())))
    lo.sort(); print('   each hot-desert study left out: ' + f'{lo[0][0]:.2f} (without {lo[0][1]}, {lo[0][2]} genomes) to {lo[-1][0]:.2f} (without {lo[-1][1]}, {lo[-1][2]} genomes)')
