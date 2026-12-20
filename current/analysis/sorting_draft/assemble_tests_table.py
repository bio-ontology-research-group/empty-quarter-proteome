#!/usr/bin/env python3
"""Assemble the per-family result table of the habitat tests (results/habitat_tests_by_family.tsv.gz).

Takes the annotation and the tree-independent statistics (comparison within genera, genomes passing the chimerism
screen, leave-out of taxonomic families, release class) from an existing table and replaces every column that depends
on the screen, the tree test or the resampling of sites with the values of a new run:
  t_<v>, q_<v>                 screen (habitat_markers.py)
  t_<v>_tree, q_<v>_tree       tree test (tree_markers.py)
  habitat_marker_<v>, _any     screen q < 0.05 and tree q < 0.05 with the same sign (two-test candidates)
  site_*_<v>, block_*_<v>      share of the draws of sites (100) and of blocks of six sites (100) in which the family was
                               returned with the sign of the all-site analysis (site_resample_collect.py)
Usage: assemble_tests_table.py BASE_TABLE SCREEN_TSV_GZ TREE_TSV_GZ SITEBOOT_BY_FAMILY_TSV_GZ OUT_TSV_GZ
No randomness."""
import sys, numpy as np, pandas as pd
BASE, SCR, TRE, SB, OUT = sys.argv[1:6]; K = ['RS', 'RD', 'DS', 'km']
H = pd.read_csv(BASE, sep='\t', low_memory=False).set_index('family'); cols = list(H.columns)
S = pd.read_csv(SCR, sep='\t', low_memory=False).set_index('og'); T = pd.read_csv(TRE, sep='\t', index_col=0); B = pd.read_csv(SB, sep='\t', index_col=0)
if set(S.index) != set(H.index): sys.exit(f'families differ: base {len(H)}, screen {len(S)}')
S, T, B = S.reindex(H.index), T.reindex(H.index), B.reindex(H.index)
for k in K:
    d = (H['t_' + k] - S['t_' + k]).abs().max(); print(f'{k}: largest |t| difference of the screen to the base table {d:.3g}; screen {int((S["q_" + k] < .05).sum())}, tree {int((T["q_" + k] < .05).sum())}')
    H['t_' + k], H['q_' + k] = S['t_' + k], S['q_' + k]; H[f't_{k}_tree'], H[f'q_{k}_tree'] = T['t_' + k], T['q_' + k]
    H['habitat_marker_' + k] = (H['q_' + k] < .05) & (H[f'q_{k}_tree'] < .05) & (np.sign(H['t_' + k]) == np.sign(H[f't_{k}_tree']))
    for s in ('site', 'block'):
        for a in ('main', 'tree', 'both'): H[f'{s}_{a}_{k}'] = B[f'{s}_{a}_{k}']
H['habitat_marker_any'] = H[['habitat_marker_' + k for k in K]].any(axis=1)
print('two-test candidates:', {k: int(H['habitat_marker_' + k].sum()) for k in K}, 'any', int(H.habitat_marker_any.sum()))
H[cols].to_csv(OUT, sep='\t', float_format='%.4g')
