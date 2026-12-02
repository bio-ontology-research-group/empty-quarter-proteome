#!/usr/bin/env python3
"""Compare a rerun of the habitat tests with the published habitat markers (sensitivity analyses, 2 Dec 2026).

A family is returned by the two tests for a variable when the screen (habitat_markers.py) and the tree test
(tree_markers.py, or sens_tree_markers_cov.py) both give q < 0.05 with the same sign, and by the three tests when in
addition the robust permutration test (robust_permutration.py) gives q < 0.05 with that sign. Published sets, from
habitat_tests_by_family.tsv.gz and rp_real.tsv.gz: the 1,295 two-test markers, the 867 three-test markers and the
154 three-test markers supported by both tests in >= 90% of 100 site draws (site_both_ columns). A published marker
is "returned again" when the rerun returns it for the same variable with the same sign.

Usage: sens_compare.py RESULT_TABLE RP_REAL LABEL MAIN_TSV_GZ TREE_TSV_GZ [RP_TSV_GZ|none] [VARS] >> OUT.tsv
VARS: comma-separated habitat variables (default RS,RD,DS,km). Writes one tab-separated row per variable and one for
the union over VARS ('any'), with a header when OUT is empty (pass --header as the only argument to print it)."""
import sys, numpy as np, pandas as pd
COLS = ['label', 'variable', 'screen', 'tree', 'two_test', 'three_test', 'pub_two', 'pub_two_returned_two', 'pub_two_returned_three',
        'pub_three', 'pub_three_returned_two', 'pub_three_returned_three', 'pub_stable154', 'pub_stable154_returned_two',
        'pub_stable154_returned_three', 'pub_two_any_overlap', 'r_screen_t']
if sys.argv[1] == '--header': print('\t'.join(COLS)); sys.exit()
H = pd.read_csv(sys.argv[1], sep='\t', low_memory=False).set_index('family'); RP0 = pd.read_csv(sys.argv[2], sep='\t', index_col=0).reindex(H.index)
label = sys.argv[3]; M = pd.read_csv(sys.argv[4], sep='\t').set_index('og').reindex(H.index); T = pd.read_csv(sys.argv[5], sep='\t', index_col=0).reindex(H.index)
RP = pd.read_csv(sys.argv[6], sep='\t', index_col=0).reindex(H.index) if len(sys.argv) > 6 and sys.argv[6] != 'none' else None
V = sys.argv[7].split(',') if len(sys.argv) > 7 else ['RS', 'RD', 'DS', 'km']
sg = lambda s: np.sign(s.fillna(0)).to_numpy()
rows = []; acc = {}
for k in V:
    pub2 = H['habitat_marker_' + k].astype(bool).to_numpy(); s0 = sg(H['t_' + k])
    pub3 = pub2 & (RP0['q_' + k] < .05).to_numpy() & (sg(RP0['t_' + k]) == s0); pub154 = pub3 & (H['site_both_' + k] >= .9).to_numpy()
    scr = (M['q_' + k] < .05).to_numpy(); tre = (T['q_' + k] < .05).to_numpy(); two = scr & tre & (sg(M['t_' + k]) == sg(T['t_' + k]))
    three = two & (RP['q_' + k] < .05).to_numpy() & (sg(RP['t_' + k]) == sg(M['t_' + k])) if RP is not None else np.zeros(len(H), bool)
    two_s = two & (sg(M['t_' + k]) == s0); three_s = three & (sg(M['t_' + k]) == s0)
    ok = M['t_' + k].notna() & H['t_' + k].notna()
    d = dict(screen=scr, tree=tre, two_test=two, three_test=three, pub_two=pub2, pub_two_returned_two=pub2 & two_s, pub_two_returned_three=pub2 & three_s,
             pub_three=pub3, pub_three_returned_two=pub3 & two_s, pub_three_returned_three=pub3 & three_s, pub_stable154=pub154,
             pub_stable154_returned_two=pub154 & two_s, pub_stable154_returned_three=pub154 & three_s)
    r = dict(label=label, variable=k, **{c: int(v.sum()) for c, v in d.items()}); r['pub_two_any_overlap'] = ''
    r['r_screen_t'] = round(float(np.corrcoef(M.loc[ok, 't_' + k], H.loc[ok, 't_' + k])[0, 1]), 4)
    if RP is None: r['three_test'] = r['pub_two_returned_three'] = r['pub_three_returned_three'] = r['pub_stable154_returned_three'] = ''
    rows.append(r)
    for c, v in d.items(): acc[c] = acc.get(c, np.zeros(len(H), bool)) | v
r = dict(label=label, variable='any', **{c: int(v.sum()) for c, v in acc.items()}); r['r_screen_t'] = ''
r['pub_two_any_overlap'] = int((acc['pub_two'] & acc['two_test']).sum())      # estimand of batch_marker_overlap.py: marker of any variable in both
if RP is None: r['three_test'] = r['pub_two_returned_three'] = r['pub_three_returned_three'] = r['pub_stable154_returned_three'] = ''
rows.append(r)
pd.DataFrame(rows)[COLS].to_csv(sys.stdout, sep='\t', index=False, header=False)
