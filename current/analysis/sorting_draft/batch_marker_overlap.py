#!/usr/bin/env python3
"""Habitat markers recomputed from within-batch compartment preferences (batch_checks.py; screen and tree test run
unchanged on batch/within_batch_in) compared with the published markers. Transect position is unchanged.
Usage: batch_marker_overlap.py RESULT_TABLE MAIN_TSV_GZ TREE_TSV_GZ OUT_TSV"""
import sys, numpy as np, pandas as pd
H = pd.read_csv(sys.argv[1], sep='\t', index_col=0, low_memory=False)
m = pd.read_csv(sys.argv[2], sep='\t', index_col=0); t = pd.read_csv(sys.argv[3], sep='\t', index_col=0).reindex(m.index); rows = []
allp = pd.Series(False, index=H.index); allb = allp.copy()
for k in ['RS', 'RD', 'DS']:
    b = ((m['q_' + k] < .05) & (t['q_' + k] < .05) & (np.sign(m['t_' + k]) == np.sign(t['t_' + k]))).reindex(H.index).fillna(False)
    h = H['habitat_marker_' + k].astype(bool); same = (np.sign(m['t_' + k].reindex(H.index)) == np.sign(H['t_' + k]))
    rows.append(dict(variable=k, published=int(h.sum()), within_batch=int(b.sum()), both=int((h & b).sum()), published_same_screen_sign=float(same[h].mean()),
                     screen_t_correlation=float(np.corrcoef(*H[['t_' + k]].join(m[['t_' + k]], rsuffix='_wb').dropna().to_numpy().T)[0, 1])))
    allp |= h; allb |= b
u = H.cls == 'match, no function'
rows.append(dict(variable='any compartment contrast', published=int(allp.sum()), within_batch=int(allb.sum()), both=int((allp & allb).sum())))
rows.append(dict(variable='any compartment contrast, function-unassigned', published=int((allp & u).sum()), within_batch=int((allb & u).sum()), both=int((allp & allb & u).sum())))
O = pd.DataFrame(rows); O.to_csv(sys.argv[4], sep='\t', index=False, float_format='%.4g'); print(O.to_string(index=False))
