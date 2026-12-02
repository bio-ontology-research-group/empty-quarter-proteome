#!/usr/bin/env python3
"""Support of the published habitat markers over repeated reruns (sensitivity analyses, 2 Dec 2026): blocks of
neighbouring sites drawn with replacement (sens_prefs.py --block B --seed i) or visit-count-matched thinning
(sens_prefs.py --thin-batch i). The support of a published marker (family and variable) is the share of reruns in
which the screen and the tree test both returned it for the same variable with the published sign (as the block_ and
site_ columns of habitat_tests_by_family.tsv.gz). Sets: 1,295 two-test, 867 three-test, 154 stable three-test
markers (see sens_compare.py). A family counts once (unique) when it reaches the threshold for at least one of its
marker variables.

Usage: sens_support.py RESULT_TABLE RP_REAL LABEL OUT_PREFIX RUN_DIR [RUN_DIR ...]
Writes OUT_PREFIX_by_marker.tsv.gz (one row per published marker and variable) and OUT_PREFIX_summary.tsv."""
import sys, numpy as np, pandas as pd
H = pd.read_csv(sys.argv[1], sep='\t', low_memory=False).set_index('family'); RP0 = pd.read_csv(sys.argv[2], sep='\t', index_col=0).reindex(H.index)
label, out, runs = sys.argv[3], sys.argv[4], sys.argv[5:]
V = ['RS', 'RD', 'DS', 'km']; sg = lambda s: np.sign(s.fillna(0)).to_numpy()
pub = {}
for k in V:
    p2 = H['habitat_marker_' + k].astype(bool).to_numpy(); s0 = sg(H['t_' + k]); p3 = p2 & (RP0['q_' + k] < .05).to_numpy() & (sg(RP0['t_' + k]) == s0)
    pub[k] = dict(two=p2, three=p3, stable154=p3 & (H['site_both_' + k] >= .9).to_numpy(), sign=s0)
cnt = {k: np.zeros(len(H)) for k in V}; n = 0; per_run = []
for r in runs:
    try:
        M = pd.read_csv(f'{r}/main.tsv.gz', sep='\t').set_index('og').reindex(H.index); T = pd.read_csv(f'{r}/tree.tsv.gz', sep='\t', index_col=0).reindex(H.index)
    except FileNotFoundError:
        print('missing', r, file=sys.stderr); continue
    n += 1; row = dict(run=r.rstrip('/').split('/')[-1])
    for k in V:
        two = (M['q_' + k] < .05).to_numpy() & (T['q_' + k] < .05).to_numpy() & (sg(M['t_' + k]) == sg(T['t_' + k]))
        hit = two & (sg(M['t_' + k]) == pub[k]['sign']); cnt[k] += hit; row[f'two_test_{k}'] = int(two.sum()); row[f'pub_two_returned_{k}'] = int((hit & pub[k]['two']).sum())
    per_run.append(row)
rows = []
for k in V:
    m = pub[k]['two']
    rows.append(pd.DataFrame({'family': H.index[m], 'variable': k, 'three_test': pub[k]['three'][m].astype(int), 'stable154': pub[k]['stable154'][m].astype(int), f'support_{label}': cnt[k][m] / n}))
B = pd.concat(rows); B.to_csv(out + '_by_marker.tsv.gz', sep='\t', index=False, float_format='%.3g')
S = []
for setname, flag in [('two-test (1,295)', None), ('three-test (867)', 'three_test'), ('stable three-test (154)', 'stable154')]:
    b = B if flag is None else B[B[flag] == 1]
    for thr in (.5, .9):
        ok = b[f'support_{label}'] >= thr; r = dict(label=label, draws=n, set=setname, threshold=thr, markers=int(b.family.nunique()))
        for k in V: r[k] = f'{int(ok[b.variable == k].sum())} of {int((b.variable == k).sum())}'
        r['unique_families'] = int(b.family[ok].nunique()); S.append(r)
S = pd.DataFrame(S); S.to_csv(out + '_summary.tsv', sep='\t', index=False); print(S.to_string(index=False))
R = pd.DataFrame(per_run); R.to_csv(out + '_per_run.tsv', sep='\t', index=False); print(R.describe().loc[['mean', 'min', 'max']].round(1).to_string())
