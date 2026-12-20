import os
#!/usr/bin/env python3
"""Neighbour-based categories: precision per predicted category, target-matched calibration, overlap with habitat
markers, and a check that a family's own annotation or its tandem copies do not supply the call.
Inputs: q2_neighbour_calls.tsv.gz, og_neighbours.tsv.gz, og_annot.tsv.gz, marker_support_by_family.tsv.gz, core_markers.tsv.gz"""
import pandas as pd, numpy as np
E6 = os.path.join(os.environ.get('ARCHIVE_INPUT','inputs'),'')
B = pd.read_csv('results/neighbour_calls_by_family.tsv.gz', sep='\t').set_index('og')
A = pd.read_csv(E6 + 'og_annot.tsv.gz', sep='\t', dtype=str).fillna('-'); A.columns = ['og', 'dark', 'n_genera', 'cog', 'ko', 'pfam', 'desc0', 'desc']; A = A.set_index('og'); A['n_genera'] = A.n_genera.astype(int)
N = pd.read_csv(E6 + 'og_neighbours.tsv.gz', sep='\t')
print('neighbour pairs', len(N), '; pairs of a family with itself', (N.og == N.partner).sum())
N = N[(N.n_genera >= 5) & (N.n_genera_adjacent >= 3)]
COG = dict(C='energy', E='amino acids', G='carbohydrates', P='inorganic ions', M='cell wall/membrane', T='signalling', K='transcription', L='replication/repair', V='defence', U='secretion', N='motility', O='turnover/chaperones', J='translation', H='coenzymes', I='lipids', F='nucleotides', Q='secondary metabolites', D='cell division', X='mobile elements')
kn = B[B.cls == 'known function'].copy(); kn['ok'] = kn.pcat == kn.true
rules = {'permissive': (1, .7), 'strict': (2, .9)}
out = []
for lab, (f, s) in rules.items():
    X = kn[(kn.f >= f) & (kn.share >= s)]; U = B[(B.cls == 'match but no function') & (B.f >= f) & (B.share >= s)]; Dk = B[(B.cls.str.startswith('unknown')) & (B.f >= f) & (B.share >= s)]
    print(f'\n== {lab}: test families {len(X)}, accuracy {X.ok.mean():.3f}; unassigned families called {len(U)}, sequence-dark called {len(Dk)}')
    for c, g in X.groupby('pcat'):
        r = X[X.true == c]
        out.append(dict(rule=lab, category=c, name=COG.get(c, c), predicted_n=len(g), precision=g.ok.mean(), true_n=len(r), recall=r.ok.mean() if len(r) else np.nan, calls_unassigned=(U.pcat == c).sum()))
    T = pd.DataFrame([o for o in out if o['rule'] == lab]).sort_values('predicted_n', ascending=False); print(T[T.predicted_n >= 20].round(3).to_string(index=False))
    # expected precision for the unassigned calls: weight category precision by the calls made for unassigned families
    pr = X.groupby('pcat').ok.mean(); w = U.pcat.value_counts(); cov = w.index.isin(pr.index)
    exp = (pr.reindex(w.index) * w).sum() / w[cov].sum(); print(f'   precision weighted by the categories called for unassigned families: {exp:.3f} (categories with a test estimate cover {w[cov].sum()} of {w.sum()} calls)')
    # target-matched: reweight test families to the distribution of neighbour weight and number of genera of the unassigned calls
    X = X.join(A.n_genera); U = U.join(A.n_genera)
    X['fb'] = pd.cut(X.f, [0, 1.5, 2, 3, 5, 99]); U['fb'] = pd.cut(U.f, [0, 1.5, 2, 3, 5, 99]); X['gb'] = pd.cut(X.n_genera, [0, 10, 20, 50, 100, 1e6]); U['gb'] = pd.cut(U.n_genera, [0, 10, 20, 50, 100, 1e6])
    acc = X.groupby(['fb', 'gb'], observed=True).ok.mean(); wt = U.groupby(['fb', 'gb'], observed=True).size(); j = pd.concat([acc, wt], axis=1, keys=['acc', 'w']).dropna()
    print(f'   accuracy reweighted to neighbour weight and number of genera of the unassigned calls: {(j.acc * j.w).sum() / j.w.sum():.3f}; median genera test {X.n_genera.median():.0f}, unassigned {U.n_genera.median():.0f}')
    # leakage: remove neighbours with the same KO or same description as the test family; recompute call
    K = N[N.og.isin(X.index)].copy(); K['pcat'] = K.partner.map(A.cog.str[0].where(~A.cog.isin(['-', '', 'S']), None)); K = K.dropna(subset=['pcat']); K['f'] = K.n_genera_adjacent / K.n_genera
    same = (K.og.map(A.ko) == K.partner.map(A.ko)) & (K.og.map(A.ko) != '-') | (K.og.map(A.desc) == K.partner.map(A.desc)) & (K.og.map(A.desc) != '-') | (K.og.map(A.pfam) == K.partner.map(A.pfam)) & (K.og.map(A.pfam) != '-')
    print(f'   neighbour pairs of test families with the same orthologue, product name or domain set as the family: {same.mean():.3f}')
    K2 = K[~same]; v = K2.groupby(['og', 'pcat']).f.sum().reset_index(); v['share'] = v.f / v.groupby('og').f.transform('sum'); b2 = v.sort_values('f', ascending=False).drop_duplicates('og').set_index('og')
    b2 = b2[(b2.f >= f) & (b2.share >= s)]; b2['true'] = A.cog.str[0].reindex(b2.index)
    print(f'   without these neighbours: {len(b2)} test families still called, accuracy {(b2.pcat == b2.true).mean():.3f}')
pd.DataFrame(out).to_csv('neighbour_precision_by_category.tsv', sep='\t', index=False, float_format='%.3f')
# overlap with habitat markers
M = pd.read_csv(os.environ['ARCHIVE_SUPPORT'], sep='\t', low_memory=False).set_index('og'); C = pd.read_csv('core_markers.tsv.gz', sep='\t').set_index('og')
un = M.index[M.cls == 'match, no function']; mk = (M[['q_RS', 'q_RD', 'q_DS', 'q_km']] < .05).any(axis=1)
print('\nfunction-unassigned families in >=20 species (marker universe):', len(un), '; habitat markers', mk[un].sum(), '; core', C.core_tree.reindex(un).sum())
allun = B.index[B.cls == 'match but no function']
for lab, (f, s) in rules.items():
    call = set(B.index[(B.cls == 'match but no function') & (B.f >= f) & (B.share >= s)])
    hm = set(un[mk[un]]); core = set(un[C.core_tree.reindex(un).fillna(False).astype(bool)]); u20 = set(un)
    print(f'{lab}: unassigned families with a neighbour call {len(call)}; of these in >=20 species {len(call & u20)}; habitat marker and call {len(call & hm)}; marker only {len(hm - call)}; call only (>=20 species) {len((call & u20) - hm)}; neither {len(u20 - hm - call)}; core marker and call {len(call & core)} of {len(core)}')
    print(f'   habitat marker or neighbour call (unassigned families): {len(hm | call)}')
