#!/usr/bin/env python3
"""Overlap of habitat marker sets between models: main (GTDB family stratum), genus stratum, genomes passing the
chimerism screen, and the tree model. Per habitat variable: retained (marker in both, same direction), lost, new,
opposite direction, not testable. Input: marker_support_by_family.tsv.gz."""
import pandas as pd, numpy as np
D = pd.read_csv('../proteome-fixes-20261123/marker_support_by_family.tsv.gz', sep='\t', low_memory=False).set_index('og')
K = ['RS', 'RD', 'DS', 'km']; names = dict(RS='root-adjacent vs surface', RD='root-adjacent vs subsurface', DS='subsurface vs surface', km='transect position')
un = D.cls == 'match, no function'; dk = D.cls == 'no database match'
rows = []
for alt in ['genus', 'pass', 'tree']:
    anyr = np.zeros(len(D), bool); anym = np.zeros(len(D), bool); anya = np.zeros(len(D), bool)
    for k in K:
        m = (D['q_' + k] < .05).to_numpy(); a = (D[f'q_{k}_{alt}'] < .05).to_numpy(); tm = D['t_' + k].to_numpy(); ta = D[f't_{k}_{alt}'].to_numpy()
        testable = np.isfinite(ta); same = np.sign(tm) == np.sign(ta)
        ret = m & a & same; opp = m & a & ~same
        rows.append(dict(model=alt, variable=names[k], main=m.sum(), alt=a.sum(), retained=ret.sum(), retained_unassigned=(ret & un).sum(), opposite=opp.sum(),
                         lost_tested=(m & testable & ~a).sum(), lost_same_direction=(m & testable & ~a & same).sum(), not_testable=(m & ~testable).sum(), new=(a & ~m).sum(),
                         new_same_direction_main=(a & ~m & same).sum()))
        anyr |= ret; anym |= m; anya |= a
    rows.append(dict(model=alt, variable='any (same variable)', main=anym.sum(), alt=anya.sum(), retained=anyr.sum(), retained_unassigned=(anyr & un).sum(), opposite=np.nan,
                     lost_tested=np.nan, lost_same_direction=np.nan, not_testable=np.nan, new=(anya & ~anym).sum(), new_same_direction_main=np.nan))
    D['core_' + alt] = anyr
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv('marker_intersections.tsv', sep='\t', index=False)
m_any = (D[[f'q_{k}' for k in K]] < .05).any(axis=1)
print('\nmain markers', m_any.sum(), 'unassigned', (m_any & un).sum(), 'dark', (m_any & dk).sum())
for lab, s in [('main and tree, same variable and direction', D.core_tree), ('main and genus', D.core_genus), ('main and tree and genus', D.core_tree & D.core_genus), ('main, tree and passing genomes', D.core_tree & D.core_pass), ('tree or genus', D.core_tree | D.core_genus)]:
    print(f'{lab}: {s.sum()} families; unassigned {(s & un).sum()}; sequence-dark {(s & dk).sum()}; assigned {(s & ~un & ~dk).sum()}')
# class composition of the core set, and tested universe
tested = D[[f't_{k}' for k in K]].notna().any(axis=1); tt = D[[f't_{k}_tree' for k in K]].notna().any(axis=1)
print('tested main', tested.sum(), 'tested tree', tt.sum(), 'tested both', (tested & tt).sum(), 'unassigned tested both', (tested & tt & un).sum())
print('core rate among unassigned', (D.core_tree & un).sum() / (tested & tt & un).sum(), 'among assigned', (D.core_tree & ~un & ~dk).sum() / (tested & tt & ~un & ~dk).sum())
# per variable core by direction
for k in K:
    c = (D['q_' + k] < .05) & (D[f'q_{k}_tree'] < .05) & (np.sign(D['t_' + k]) == np.sign(D[f't_{k}_tree']))
    print(k, 'core', c.sum(), 'positive', (c & (D['t_' + k] > 0)).sum(), 'negative', (c & (D['t_' + k] < 0)).sum(), 'unassigned', (c & un).sum(), 'dark', (c & dk).sum())
    D['core_' + k] = c
D[[c for c in D.columns if c.startswith('core_')]].to_csv('core_markers.tsv.gz', sep='\t')
# COG categories in core, root vs surface
