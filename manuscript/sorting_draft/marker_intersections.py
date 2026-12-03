#!/usr/bin/env python3
"""Overlap of the families of the screen with the other analyses: comparison within genera, genomes passing the
chimerism screen, and the tree test. Per habitat variable: retained (returned by both, same direction), opposite
direction, lost, not testable, new; and the union over the variables.
Usage: marker_intersections.py RESULT_TABLE OUT_TSV   (RESULT_TABLE = results/habitat_tests_by_family.tsv.gz)"""
import sys, pandas as pd, numpy as np
D = pd.read_csv(sys.argv[1], sep='\t', low_memory=False).set_index('family')
K = ['RS', 'RD', 'DS', 'km']; names = dict(RS='root-adjacent vs surface', RD='root-adjacent vs subsurface', DS='subsurface vs surface', km='transect position')
un = (D.cls == 'match, no function').to_numpy(); rows = []
for alt in ['genus', 'pass', 'tree']:
    anyr = np.zeros(len(D), bool); anym = np.zeros(len(D), bool); anya = np.zeros(len(D), bool)
    for k in K:
        m = (D['q_' + k] < .05).to_numpy(); a = (D[f'q_{k}_{alt}'] < .05).to_numpy(); tm = D['t_' + k].to_numpy(); ta = D[f't_{k}_{alt}'].to_numpy()
        testable = np.isfinite(ta); same = np.sign(tm) == np.sign(ta); ret = m & a & same; opp = m & a & ~same
        rows.append(dict(model=alt, variable=names[k], main=m.sum(), alt=a.sum(), retained=ret.sum(), retained_unassigned=(ret & un).sum(), opposite=opp.sum(),
                         lost_tested=(m & testable & ~a).sum(), lost_same_direction=(m & testable & ~a & same).sum(), not_testable=(m & ~testable).sum(), new=(a & ~m).sum(),
                         new_same_direction_main=(a & ~m & same).sum(), main_testable_same_direction=round(float((m & testable & same).sum() / (m & testable).sum()), 3)))
        anyr |= ret; anym |= m; anya |= a
    rows.append(dict(model=alt, variable='any (same variable)', main=anym.sum(), alt=anya.sum(), retained=anyr.sum(), retained_unassigned=(anyr & un).sum(), new=(anya & ~anym).sum()))
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv(sys.argv[2], sep='\t', index=False)
