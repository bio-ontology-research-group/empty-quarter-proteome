#!/usr/bin/env python3
"""Class of marker families (assigned / unassigned function) from the release annotation transferred by the gene
crosswalk (family_annotation_long.tsv.gz), compared with the class used in the draft."""
import pandas as pd, numpy as np
P = pd.read_csv('../../data-paper-fix-20261123/crosswalk/family_annotation_long.tsv.gz', sep='\t', dtype={'cog': str, 'ko': str}, keep_default_na=False)
R = pd.read_csv('../fable-pilots/explore6/q1_family_assoc_annotated.tsv.gz', sep='\t').set_index('og')
P = P[P.og.isin(R.index)]
n = P.groupby('og').n.sum(); m = P[P.cls.isin(['exact', 'same_stop'])]
nm = m.groupby('og').n.sum()
tc = m.groupby(['og', 'cog']).n.sum().reset_index().sort_values('n', ascending=False).drop_duplicates('og').set_index('og').cog
tk = m.groupby(['og', 'ko']).n.sum().reset_index().sort_values('n', ascending=False).drop_duplicates('og').set_index('og').ko
inf = m[~m.cog.isin(['-', 'S', '']) | ~m.ko.isin(['-', ''])].groupby('og').n.sum()
D = R.join(pd.DataFrame({'n_genes': n, 'n_matched': nm, 'top_cog': tc, 'top_ko': tk, 'n_inf': inf}))
D[['n_matched', 'n_inf']] = D[['n_matched', 'n_inf']].fillna(0); D['top_cog'] = D.top_cog.fillna('NA'); D['top_ko'] = D.top_ko.fillna('NA')
D['rel'] = np.where(D.top_cog.isin(['-', 'S', '', 'NA']) & D.top_ko.isin(['-', '', 'NA']), 'unassigned', 'assigned')
D['pub'] = D.cls.map({'known function': 'assigned', 'match, no function': 'unassigned', 'no database match': 'dark'})
D['marker'] = (D[['q_RS', 'q_RD', 'q_DS', 'q_km']] < .05).any(axis=1); D['frac_inf'] = D.n_inf / D.n_matched.clip(lower=1)
for lab, X in [('all families in >=20 species', D), ('markers', D[D.marker])]:
    Y = X[X.pub != 'dark']; print(f'\n== {lab}: {len(X)}; member genes matched to the release annotation {X.n_matched.sum()/X.n_genes.sum():.3f}')
    print(pd.crosstab(Y.pub, Y.rel).to_string())
    U = Y[(Y.pub == 'unassigned') & (Y.rel == 'unassigned')]
    print(f'   unassigned in both: {len(U)}; of these no matched member {(U.n_matched == 0).sum()}; no member with category or KO {(U.n_inf == 0).sum()}; fewer than 10% of members with category or KO {(U.frac_inf < .1).sum()}')
    print(f'   agreement {(Y.pub == Y.rel).mean():.4f}')
k = 'RS'; v = D['t_' + k].notna(); s = D['q_' + k] < .05
for c in ['assigned', 'unassigned']:
    print(f'release class {c}: RS tested {(v & (D.rel == c) & (D.pub != "dark")).sum()}, markers {(s & (D.rel == c) & (D.pub != "dark")).sum()}')
D[['pub', 'rel', 'marker', 'n_genes', 'n_matched', 'n_inf', 'frac_inf', 'top_cog', 'top_ko']].to_csv('family_class_release.tsv.gz', sep='\t')
