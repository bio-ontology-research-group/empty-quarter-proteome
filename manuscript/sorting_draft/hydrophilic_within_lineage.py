#!/usr/bin/env python3
"""Share of hydrophilic, glycine-rich proteins per genome: hot-desert soils against other soils, within lineages and
with GC content. Sets: Rub' al-Khali and SPIRE desert soil (hot desert) against SPIRE cold/polar and other soil.
Model: logit-like response log((k + 0.5) / (n - k + 0.5)) ~ desert + GC + GC^2 + log10 genome size, with one intercept
per lineage (class, order or family); cluster bootstrap over lineages."""
import sys
from pathlib import Path
import pandas as pd, numpy as np
D = pd.read_csv(sys.argv[1], sep='\t', low_memory=False)
if len(sys.argv)>2:
    excluded=set(Path(sys.argv[2]).read_text().split())
    D=D[~D.genome.isin(excluded)].copy()
S = D[D.set.isin(['eq_soil', 'spire_hot_desert_soil', 'spire_cold_soil_polar', 'spire_other_soil']) & (D.n_proteins >= 500)].copy()
S['desert'] = S.set.isin(['eq_soil', 'spire_hot_desert_soil']).astype(float)
S['y'] = np.log((S.n_hydrophilic_gly + .5) / (S.n_proteins - S.n_hydrophilic_gly + .5)); S['gc'] = S.gc_pct / 100; S['ls'] = np.log10(S.size_bp)
S['class'] = S['class'].replace({'Actinomycetia': 'Actinomycetes'})
print('genomes', len(S), S.set.value_counts().to_dict()); print('median share %', S.groupby('set').share_pct.median().round(3).to_dict())
print('median GC', S.groupby('set').gc_pct.median().to_dict())
def fit(X, rank, covs, rng=None):
    X = X.dropna(subset=[rank] + covs + ['y'])
    g = X.groupby(rank).desert.agg(['sum', 'size']); ok = g.index[(g['sum'] > 0) & (g['sum'] < g['size'])]      # lineages with both kinds
    X = X[X[rank].isin(ok)]
    def est(Z):
        c = lambda v: v - v.groupby(Z[rank].values).transform('mean')
        M = np.column_stack([c(Z[k]) for k in ['desert'] + covs]); b = np.linalg.lstsq(M, c(Z.y).values, rcond=None)[0]; return b[0]
    b = est(X); lin = X[rank].unique(); grp = {k: v for k, v in X.groupby(rank)}
    bs = []
    r = np.random.default_rng(1)
    for _ in range(500):
        Z = pd.concat([grp[k].assign(**{rank: f'{k}_{i}'}) for i, k in enumerate(r.choice(lin, len(lin)))]); bs.append(est(Z))
    lo, hi = np.percentile(bs, [2.5, 97.5]); return b, lo, hi, len(X), len(lin), int(X.desert.sum())
print('\nrank\tcovariates\tfold (desert/other)\t95% interval\tgenomes\tlineages\tdesert genomes')
for sets, lab in [(['eq_soil', 'spire_hot_desert_soil', 'spire_cold_soil_polar', 'spire_other_soil'], 'all desert vs other'),
                  (['spire_hot_desert_soil', 'spire_cold_soil_polar', 'spire_other_soil'], 'SPIRE only'),
                  (['eq_soil', 'spire_cold_soil_polar', 'spire_other_soil'], "Rub' al-Khali vs other")]:
    X = S[S.set.isin(sets)]; print(lab)
    for rank in ['phylum', 'class', 'order', 'family', 'genus']:
        for covs in ([], ['gc'], ['gc', 'gc2', 'ls']):
            Z = X.assign(gc2=X.gc ** 2)
            try:
                b, lo, hi, n, nl, nd = fit(Z, rank, covs)
                print(f'  {rank}\t{"+".join(covs) or "none"}\t{np.exp(b):.2f}\t{np.exp(lo):.2f} to {np.exp(hi):.2f}\t{n}\t{nl}\t{nd}')
            except Exception as e: raise RuntimeError(f'{rank} {covs}: {e}') from e
# crude, no lineage
X = S; print('crude ratio of medians', (X[X.desert == 1].share_pct.median() / X[X.desert == 0].share_pct.median()).round(2))
c = np.corrcoef(S.dropna(subset=['gc']).gc, S.dropna(subset=['gc']).y)[0, 1]; print('correlation of share with GC', round(c, 3))
