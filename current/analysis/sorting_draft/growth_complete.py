#!/usr/bin/env python3
"""Predicted minimal doubling time (gRodon) and genome completeness: is the relation between doubling time and
compartment preference the same in genomes at least 90% complete as in all genomes with a prediction?
Prints, for all genomes with a prediction and for those at least 90% complete (CheckM2): number of genomes, Pearson and
Spearman correlation of log10 doubling time with the two root-adjacent preferences (species with a preference from at
least ten sites, as in the tests), the correlation of log10 doubling time with completeness, raw and within GTDB
families, and the number of ribosomal protein genes that the prediction used.
Usage: growth_complete.py GENOME_TRAITS Q4_SPECIES_PREF OUT_TSV   (genome_traits.tsv with doubling_time_h; no randomness)"""
import sys, numpy as np, pandas as pd
from scipy.stats import pearsonr, spearmanr
T = pd.read_csv(sys.argv[1], sep='\t', low_memory=False).set_index('mag'); P = pd.read_csv(sys.argv[2], sep='\t').set_index('mag')
T['log_dt'] = np.log10(pd.to_numeric(T.doubling_time_h, errors='coerce')); T = T[np.isfinite(T.log_dt)]
rows = []
for lab, t in (('all genomes with a prediction', T), ('completeness >= 90%', T[T.completeness >= 90]), ('completeness < 90%', T[T.completeness < 90])):
    r = dict(set=lab, genomes=len(t), median_dt_h=round(10 ** t.log_dt.median(), 2), median_ribosomal_genes=t.n_ribo_cds.median())
    for k in ('RS', 'RD'):
        ok = P.index.intersection(t.index); x = P.loc[ok]; x = x[np.isfinite(x[k + '_all']) & (x[k + '_all_n'] >= 10)]
        r['n_' + k] = len(x); r['pearson_' + k] = round(pearsonr(t.log_dt[x.index], x[k + '_all'])[0], 3); r['spearman_' + k] = round(spearmanr(t.log_dt[x.index], x[k + '_all'])[0], 3)
    r['pearson_dt_completeness'] = round(pearsonr(t.log_dt, t.completeness)[0], 3)
    g = t[t.family.notna()]; c = g.groupby('family')[['log_dt', 'completeness']].transform(lambda v: v - v.mean()); k = g.groupby('family').log_dt.transform('size') >= 5
    r['pearson_dt_completeness_within_family'] = round(pearsonr(c.log_dt[k], c.completeness[k])[0], 3); r['genomes_within_family'] = int(k.sum())
    rows.append(r)
O = pd.DataFrame(rows); O.to_csv(sys.argv[3], sep='\t', index=False); print(O.T.to_string())
