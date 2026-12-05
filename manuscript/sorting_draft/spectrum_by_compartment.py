#!/usr/bin/env python3
"""Mutation-type make-up of rare within-population variants (silent and intergenic positions) by sand compartment.
Input: u1_sbs6_spectrum.tsv.gz (rare variants and callable sites per sample x genome x substitution class).
For each sample x genome, the rate of each of the six substitution classes per callable site is divided by the
sum of the six rates (opportunity-normalised share). Pairs: same genome, site and visit in two compartments;
replicates averaged, visits averaged per site, then sites averaged per genome. Test: Wilcoxon signed-rank over
genomes; also the share of sites with a positive mean difference.
Usage: spectrum_by_compartment.py u1_sbs6_spectrum.tsv.gz [min rare variants, default 500]"""
import sys, pandas as pd, numpy as np
from pathlib import Path
from scipy.stats import wilcoxon
d = pd.read_csv(sys.argv[1], sep='\t'); MINV = int(sys.argv[2]) if len(sys.argv) > 2 else 500
excluded = set((Path(__file__).parent / 'inputs/excluded_genomes.txt').read_text().split())
d = d[d.region.isin(['S', 'I']) & ~d.genome.isin(excluded)]
k = ['sample', 'trip', 'site', 'compartment', 'genome']
g = d.groupby(k + ['sbs6'], as_index=False)[['variant_count', 'opportunity_count']].sum()
g['rate'] = g.variant_count / g.opportunity_count
w = g.pivot_table(index=k, columns='sbs6', values='rate'); n = g.groupby(k).variant_count.sum()
w = w[n.reindex(w.index) >= MINV]
sh = w.div(w.sum(axis=1), axis=0)
sh['transitions'] = sh['C>T'] + sh['T>C']; sh['CT_over_TC'] = w['C>T'] / w['T>C']; sh['CA_over_TA'] = w['C>A'] / w['T>A']
print('sample x genome profiles kept', len(sh), 'genomes', sh.index.get_level_values('genome').nunique())
print('mean opportunity-normalised share by compartment'); print(sh.groupby('compartment').mean().round(4).to_string())
m = sh.groupby(['genome', 'site', 'trip', 'compartment']).mean().unstack('compartment')
cols = [c for c in sh.columns]
for a, b in [('S', 'D'), ('S', 'PR'), ('D', 'PR')]:
    print(f'\n{a} minus {b}')
    for c in cols:
        x = (m[(c, a)] - m[(c, b)]).dropna()
        ps = x.groupby(['genome', 'site']).mean()
        pg = ps.groupby('genome').mean(); psite = ps.groupby('site').mean()
        p = wilcoxon(pg).pvalue if len(pg) > 10 else np.nan
        base = m[(c, b)].mean()
        print(f'  {c:12s} diff {pg.mean():+.5f} ({100*pg.mean()/base:+.1f}% of {b} mean {base:.4f})  genomes {len(pg)} positive {np.mean(pg>0):.2f} p {p:.1e}  sites {len(psite)} positive {np.mean(psite>0):.2f}')
