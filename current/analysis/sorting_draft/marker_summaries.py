#!/usr/bin/env python3
"""Small summary tables behind Fig. 2 (habitat markers) that were previously only printed in logs.

1. site_resample_intervals.tsv: per habitat variable (and 'any') and rule (screen, tree, both = two tests), the number
   of families in the analysis of all sites and the 2.5th percentile, median and 97.5th percentile of the number over
   100 draws of the 59 sites with replacement and over 100 draws of blocks of six neighbouring sites. Parsed from
   site_resample_summary.txt, the printed output of site_resample_collect.py (Shaheen, 23 Nov 2026, 209 draws).
2. lineage_replication.tsv: per habitat variable, the median number of strong associations (|t| > 4) of the screen
   in one random half of the taxonomic families, the mean share of them with the same sign in the other half (with
   range over divisions) and the mean share with the same sign and |t| > 2. Parsed from the printed output of
   habitat_markers.py run with --splits 30.

Command:
  python3 habitat_markers.py INPUT screen_splits --cov completeness,contamination,size --cov-both --perm 1 --splits 30 \
      > results/screen_splits.log
  python3 marker_summaries.py results/site_resample_summary.txt results/screen_splits.log results
Usage: marker_summaries.py SITE_RESAMPLE_SUMMARY SCREEN_SPLITS_LOG|none OUTDIR"""
import re, sys, pandas as pd
from pathlib import Path
import numpy as np

VARS = {'root-adjacent vs surface': 'RS', 'root-adjacent vs subsurface': 'RD', 'subsurface vs surface': 'DS', 'position along transect': 'km'}
RULE = {'main': 'screen', 'tree': 'tree', 'both': 'both'}


def site_intervals(path):
    rows = []; scheme = None; allsite = {}
    for line in open(path):
        m = re.match(r'all sites \(draw 0\): (.*)', line)
        if m:
            for k, a, b, c in re.findall(r'(\w+) main (\d+) tree (\d+) both (\d+)', m.group(1)):
                allsite[(k, 'screen')], allsite[(k, 'tree')], allsite[(k, 'both')] = int(a), int(b), int(c)
        m = re.match(r'\s+any variable, (main|tree|both): (\d+)$', line)
        if m and scheme is None: allsite[('any', RULE[m.group(1)])] = int(m.group(2))
        m = re.match(r'== (sites with replacement|blocks of six sites): (\d+) draws', line)
        if m: scheme = 'sites' if m.group(1).startswith('sites') else 'blocks_of_six'; continue
        if line.startswith('== '): scheme = None
        if scheme is None: continue
        m = re.match(r'\s+(RS|RD|DS|km): ', line)
        if m:
            for a, lo, hi, med in re.findall(r'(main|tree|both): markers per draw (\d+)-(\d+) \(median (\d+)\)', line):
                rows.append(dict(resampling=scheme, variable=m.group(1), rule=RULE[a], lo_2_5=int(lo), median=int(med), hi_97_5=int(hi)))
        m = re.match(r'\s+any variable, (main|tree|both): (\d+)-(\d+) \(median (\d+)\)', line)
        if m: rows.append(dict(resampling=scheme, variable='any', rule=RULE[m.group(1)], lo_2_5=int(m.group(2)), median=int(m.group(4)), hi_97_5=int(m.group(3))))
    T = pd.DataFrame(rows); T.insert(3, 'all_sites', [allsite.get((v, r)) for v, r in zip(T.variable, T.rule)])
    return T


def lineage(path):
    rows = []; cur = None
    for line in open(path):
        m = re.match(r'== (.+?): species', line)
        if m: cur = VARS[m.group(1)]
        m = re.search(r'replication over (\d+) random splits: strong in group 1 \(median\) (\d+), same sign in group 2 ([\d.]+) \(range ([\d.]+) to ([\d.]+)\), same sign and \|t\|>2 ([\d.]+)', line)
        if m and cur:
            rows.append(dict(variable=cur, divisions=int(m.group(1)), strong_median=int(m.group(2)), same_sign=float(m.group(3)),
                             same_sign_min=float(m.group(4)), same_sign_max=float(m.group(5)), same_sign_t2=float(m.group(6))))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    if len(sys.argv) != 4: sys.exit(__doc__)
    S = site_intervals(sys.argv[1])
    # The published point estimate comes from the primary tests. Bootstrap draw 0
    # reconstructs rounded preferences and can move a boundary call.
    primary = Path(sys.argv[3]) / 'habitat_tests_by_family.tsv.gz'
    H = pd.read_csv(primary, sep='\t', index_col=0)
    screen = pd.DataFrame({k: H['q_'+k] < .05 for k in ['RS','RD','DS','km']})
    tree = pd.DataFrame({k: H['q_'+k+'_tree'] < .05 for k in screen})
    both = screen & tree & pd.DataFrame({k: np.sign(H['t_'+k]) == np.sign(H['t_'+k+'_tree']) for k in screen})
    masks = {'screen': screen, 'tree': tree, 'both': both}
    S['all_sites'] = [int(masks[r].any(axis=1).sum() if k == 'any' else masks[r][k].sum()) for k,r in zip(S.variable,S.rule)]
    S.to_csv(f'{sys.argv[3]}/site_resample_intervals.tsv', sep='\t', index=False); print(S.to_string(index=False))
    if len(S) != 30: sys.exit(f'expected 30 interval rows, got {len(S)}')
    if sys.argv[2] == 'none': sys.exit(0)             # site intervals only (the lineage table does not depend on the trees)
    L = lineage(sys.argv[2]); L.to_csv(f'{sys.argv[3]}/lineage_replication.tsv', sep='\t', index=False); print(L.to_string(index=False))
    if len(L) != 4: sys.exit(f'expected 4 lineage rows, got {len(L)}')
