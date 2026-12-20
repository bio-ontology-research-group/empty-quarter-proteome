#!/usr/bin/env python3
"""Effect of the annotation join on the class of protein families (assigned function / function-unassigned).
Inputs: audit_by_family.tsv.gz (audit_join.py) and the marker table q1_family_assoc_annotated.tsv.gz."""
import sys, pandas as pd, numpy as np
A = pd.read_csv('audit_by_family.tsv.gz', sep='\t', dtype={'top_cog_exact': str, 'top_ko_exact': str, 'top_cog_stop': str, 'top_ko_stop': str}, keep_default_na=False).set_index('og')
R = pd.read_csv(sys.argv[1], sep='\t').set_index('og')
D = R.join(A, how='left')
print('families in the marker table', len(R), '; with audit row', D.n_genes.notna().sum())
D['marker'] = (D[['q_RS', 'q_RD', 'q_DS', 'q_km']] < 0.05).any(axis=1)
D['tested'] = D[['t_RS', 't_RD', 't_DS', 't_km']].notna().any(axis=1)
D['n_exact'] = D.joined_egg + D.joined_noegg; D['n_stop'] = D.stop_egg + D.stop_noegg
D['n_none'] = D.n_genes - D.n_exact - D.n_stop
def cls(cog, ko): return np.where(cog.isin(['-', '', 'S', 'NA']) & ko.isin(['-', '', 'NA']), 'unassigned', 'assigned')
D['c_exact'] = cls(D.top_cog_exact, D.top_ko_exact); D['c_stop'] = cls(D.top_cog_stop, D.top_ko_stop)
D['pub'] = D.cls.map({'known function': 'assigned', 'match, no function': 'unassigned', 'no database match': 'dark'})
for lab, X in [('all families in >= 20 species', D), ('tested families', D[D.tested]), ('marker families', D[D.marker])]:
    print(f'\n=== {lab}: {len(X)}')
    g = X.n_genes.sum()
    print(f'  member genes {int(g)}: joined exactly {X.n_exact.sum()/g:.3f}, joined by stop only {X.n_stop.sum()/g:.3f}, not joined {X.n_none.sum()/g:.3f}')
    for c in ['assigned', 'unassigned', 'dark']:
        Y = X[X.pub == c]
        if not len(Y): continue
        g = Y.n_genes.sum(); fr = Y.n_exact / Y.n_genes
        print(f'  published class {c}: {len(Y)} families; genes joined exactly {Y.n_exact.sum()/g:.3f}, by stop {Y.n_stop.sum()/g:.3f}; families with no joined member {(Y.n_exact == 0).sum()}, with < 50% joined {(fr < .5).sum()}, median share joined {fr.median():.3f}')
    Y = X[X.pub != 'dark']
    print('  published class vs class from all exactly joined members:\n', pd.crosstab(Y.pub, Y.c_exact).to_string())
    print('  published class vs class after adding stop-codon joins:\n', pd.crosstab(Y.pub, Y.c_stop).to_string())
    U = X[X.pub == 'unassigned']
    egg = U.joined_egg / U.n_exact.clip(lower=1)
    print(f'  unassigned families ({len(U)}): no joined member {(U.n_exact == 0).sum()}; joined members but none with an eggNOG record {((U.n_exact > 0) & (U.joined_egg == 0)).sum()}; '
          f'majority of joined members with an eggNOG record {(egg > .5).sum()}; any member with COG other than S or a KO (exact) {((U.n_coginf_exact > 0) | (U.n_ko_exact > 0)).sum()}, (with stop joins) {((U.n_coginf_stop > 0) | (U.n_ko_stop > 0)).sum()}; '
          f'at least 20% of annotated members informative (with stop joins) {(((U.n_coginf_stop.clip(lower=U.n_ko_stop)) / (U.n_exact + U.n_stop).clip(lower=1)) >= .2).sum()}')
D[['pub', 'c_exact', 'c_stop', 'marker', 'n_genes', 'n_exact', 'n_stop', 'n_none', 'joined_egg', 'stop_egg', 'n_coginf_exact', 'n_ko_exact', 'n_coginf_stop', 'n_ko_stop']].to_csv('family_join_class.tsv.gz', sep='\t')
