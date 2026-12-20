#!/usr/bin/env python3
"""Counts quoted in the text that no other script prints, recomputed from the result tables.

Definitions as in checks.py: two-test candidate = screen and tree test q < 0.05 with the same sign; habitat marker =
two-test candidate with robust permutation q < 0.05 and the sign of the screen; stable = habitat marker with site
support >= 0.9. Prints: markers and stable markers per variable and direction and for groups of variables; classes of
the markers; union with the neighbour calls; markers of the defence category; the families of the loci figure and
their partner families; agreement of the permutation test between seeds and with adaptive shrinkage.
Usage: marker_text_counts.py RESULTS [RP_SECOND_SEED_TSV_GZ] [RP_SHRINKAGE_TSV_GZ] > results/marker_text_counts.txt
No randomness."""
import sys, os, numpy as np, pandas as pd
R = sys.argv[1]; K = ['RS', 'RD', 'DS', 'km']
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40); pd.set_option('display.max_colwidth', 60); pd.set_option('display.max_rows', 200)
M = pd.read_csv(f'{R}/habitat_tests_by_family.tsv.gz', sep='\t', low_memory=False).set_index('family')
C = pd.read_csv(f'{R}/habitat_marker_candidates.tsv.gz', sep='\t')
C['three'] = (C.rp_q < .05) & (np.sign(C.rp_t) == np.sign(C.screen_t)); C['stable'] = C.three & (C.site_support >= .9)
nf = lambda x: x.family.nunique()
print('== candidates, markers and stable markers')
for k in K:
    x = C[C.variable == k]
    print(f'{k}: two-test {len(x)}; three-test {x.three.sum()} (+ {(x.three & (x.direction == "+")).sum()}, - {(x.three & (x.direction == "-")).sum()}); '
          f'stable {x.stable.sum()} (+ {(x.stable & (x.direction == "+")).sum()}, - {(x.stable & (x.direction == "-")).sum()}); '
          f'two-test with site support >= 0.9: {(x.site_support >= .9).sum()}, >= 0.5: {(x.site_support >= .5).sum()}; three-test >= 0.5: {(x.three & (x.site_support >= .5)).sum()}')
for lab, ks in (('all four variables', K), ('compartment contrasts RS, RD, DS', K[:3]), ('root contrasts RS, RD', K[:2])):
    x = C[C.variable.isin(ks)]
    print(f'{lab}: two-test families {nf(x)} (rows {len(x)}); marker families {nf(x[x.three])} (rows {x.three.sum()}); stable families {nf(x[x.stable])} (rows {x.stable.sum()}); '
          f'marker families with site support >= 0.5: {nf(x[x.three & (x.site_support >= .5)])}')
for lab, x in (('markers', C[C.three]), ('stable markers', C[C.stable])):
    g = x.groupby('family').block_support.max()
    print(f'{lab}: families supported in blocks of six sites in >= 50% of draws {(g >= .5).sum()}, >= 90% {(g >= .9).sum()} of {len(g)}')
print('opposite direction in the two tests:', int(sum(((M["q_" + k] < .05) & (M[f"q_{k}_tree"] < .05) & (np.sign(M["t_" + k]) != np.sign(M[f"t_{k}_tree"]))).sum() for k in K)))
ps = np.array([M.at[f, f'q_{k}_pass'] < .05 and np.sign(M.at[f, f't_{k}_pass']) == np.sign(t) for f, k, t in zip(C.family, C.variable, C.screen_t)])
print(f'returned by the screen on the genomes that pass the chimerism screen, same variable and direction: {nf(C[ps])} of the {nf(C)} two-test candidates, {nf(C[ps & C.three])} of the {nf(C[C.three])} markers')
sp = sum(((M['q_' + k] < .05) & (M[f'q_{k}_pass'] < .05) & (np.sign(M['t_' + k]) == np.sign(M[f't_{k}_pass']))).to_numpy() for k in K) > 0
print(f'families of the screen returned on those genomes for the same variable and direction: {int(sp.sum())}; families returned on those genomes: {int((M[[f"q_{k}_pass" for k in K]] < .05).any(axis=1).sum())}')
print('\n== classes')
f3 = C[C.three].groupby('family')['class'].first(); fs = C[C.stable].groupby('family')['class'].first(); f2 = C.groupby('family')['class'].first()
tested = M[['t_' + k for k in K]].notna().any(axis=1)
for cl in ('match, no function', 'known function', 'no database match'):
    n = int((tested & (M.cls == cl)).sum())
    print(f'{cl}: families of the table {(M.cls == cl).sum()}, tested in the screen {n}; two-test {(f2 == cl).sum()}; markers {(f3 == cl).sum()} ({100 * (f3 == cl).sum() / n:.2f}% of tested); stable {(fs == cl).sum()}')
un3 = f3.index[f3 == 'match, no function']
print('release class of the function-unassigned markers:', M.loc[un3, 'class_release'].value_counts().to_dict())
N = pd.read_csv(f'{R}/neighbour_calls_by_family.tsv.gz', sep='\t')
for nm, f, s in (('permissive', 1, .7), ('strict', 2, .9)):
    U = set(N.loc[(N.f >= f) & (N.share >= s) & (N.cls == 'match but no function'), 'og'])
    print(f'function-unassigned families with a {nm} neighbour call {len(U)}; or marker {len(U | set(un3))}; and marker {len(U & set(un3))}')
print('\n== markers of the defence category (COG V)')
V = C[C.three & C.cog.fillna('').str.contains('V')]
print(f'families {nf(V)}; root contrasts {nf(V[V.variable.isin(K[:2])])}, of them more frequent beside roots {nf(V[V.variable.isin(K[:2]) & (V.direction == "+")])}')
print(V[['family', 'variable', 'direction', 'cog', 'pfam', 'desc', 'site_support']].to_string(index=False))
print('\n== families of the loci figure')
if os.path.exists(f'{R}/loci_figure_families.tsv'):
    for _, r in pd.read_csv(f'{R}/loci_figure_families.tsv', sep='\t').iterrows():
        print(r.label); x = C[C.family == r.focal_family]
        print(x[['variable', 'direction', 'screen_t', 'tree_t', 'rp_t', 'rp_q', 'site_support', 'block_support', 'species', 'phyla', 'three', 'stable']].to_string(index=False) if len(x) else '  not a two-test candidate')
x = C[C.stable & (C.variable == 'km') & C.pfam.fillna('').str.contains('CstA|ArsA_ATPase|ADH_zinc_N')]
print('stable markers of transect position with CstA, ArsA or zinc alcohol dehydrogenase domains'); print(x[['family', 'direction', 'pfam', 'site_support', 'species']].to_string(index=False))
print('\n== permutation test')
RP = pd.read_csv(f'{R}/rp_real.tsv.gz', sep='\t').set_index('og')
print('families returned by the permutation test:', {k: int((RP['q_' + k] < .05).sum()) for k in K}, 'any', int((RP[['q_' + k for k in K]] < .05).any(axis=1).sum()))
m3 = set(C.loc[C.three, 'family']); p3 = set(zip(C.family[C.three], C.variable[C.three]))
for lab, p in zip(('second seed', 'adaptive shrinkage'), sys.argv[2:4]):
    if not os.path.exists(p): continue
    X = pd.read_csv(p, sep='\t', index_col=0)
    for k in K:                                   # a variable that the run did not cover keeps the values of the main run
        if 'q_' + k not in X.columns: X['q_' + k], X['t_' + k] = RP['q_' + k].reindex(X.index), RP['t_' + k].reindex(X.index); print(f'  ({lab}: {k} taken from the main run)')
    ok = np.array([f in X.index and X.at[f, 'q_' + k] < .05 and np.sign(X.at[f, 't_' + k]) == np.sign(t) for f, k, t in zip(C.family, C.variable, C.screen_t)])
    s3 = set(C.family[ok]); sp = set(zip(C.family[ok], C.variable[ok]))
    print(f'{lab}: supports {len(s3)} of the {nf(C)} two-test candidates ({len(sp)} rows); {len(s3 & m3)} of them among the {len(m3)} markers; markers returned for the same variable {len({f for f, k in sp & p3})}; either {len(s3 | m3)}')
