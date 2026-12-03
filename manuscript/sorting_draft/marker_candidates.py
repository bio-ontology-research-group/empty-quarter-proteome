#!/usr/bin/env python3
"""Downloadable list of the 1,307 candidate habitat markers: per habitat variable for which a family is a marker, the
direction, screen and tree statistics and q values, support over resampled sites and blocks, carrier counts and
lineage spread (species, genera, families, phyla carrying it), annotation class, and the result of the robust
permutration test (Tran et al. 2026) with and without adaptive shrinkage.
Usage: marker_candidates.py RESULT_TABLE OG_BY_SPECIES TAXONOMY RP_TSV RPASH_TSV OUT"""
import sys, gzip, numpy as np, pandas as pd
H = pd.read_csv(sys.argv[1], sep='\t', index_col=0, low_memory=False)
T = pd.read_csv(sys.argv[3], sep='\t').set_index('genome').iloc[:, -1].str.split(';', expand=True)
RP = {k: pd.read_csv(p, sep='\t', index_col=0) for k, p in (('rp', sys.argv[4]), ('rpash', sys.argv[5])) if p != 'none'}
mk = H[H.habitat_marker_any.astype(bool)]; keep = set(mk.index); lin = {}
for l in gzip.open(sys.argv[2], 'rt'):
    og, d, sps = l.rstrip('\n').split('\t')
    if og in keep:
        s = [x for x in sps.split(',') if x in T.index]; t = T.loc[s]
        lin[og] = dict(species=len(sps.split(',')), genera=t[5].replace('g__', np.nan).nunique(), families=t[4].replace('f__', np.nan).nunique(), phyla=t[1].nunique(),
                       top_phylum=t[1].value_counts().index[0][3:] if len(t) else '', top_phylum_share=round(t[1].value_counts(normalize=True).iloc[0], 3) if len(t) else np.nan)
rows = []
for og, r in mk.iterrows():
    for k in ['RS', 'RD', 'DS', 'km']:
        if not bool(r['habitat_marker_' + k]): continue
        row = dict(family=og, variable=k, direction='+' if r['t_' + k] > 0 else '-', screen_t=r['t_' + k], screen_q=r['q_' + k], genus_t=r['t_%s_genus' % k], tree_t=r['t_%s_tree' % k], tree_q=r['q_%s_tree' % k],
                   site_support=r['site_both_' + k], block_support=r['block_both_' + k], class_=r['cls'], cog=r['cog'], pfam=r['pfam'], desc=r['desc'], **lin.get(og, {}))
        for tag, R in RP.items():
            if og in R.index: row[f'{tag}_t'] = R.at[og, 't_' + k] if 't_' + k in R else np.nan; row[f'{tag}_q'] = R.at[og, 'q_' + k] if 'q_' + k in R else np.nan
        rows.append(row)
O = pd.DataFrame(rows).rename(columns={'class_': 'class'}); O.to_csv(sys.argv[6], sep='\t', index=False, float_format='%.4g')
print(len(O), 'rows', O.family.nunique(), 'families'); print(O.groupby('variable').size())
