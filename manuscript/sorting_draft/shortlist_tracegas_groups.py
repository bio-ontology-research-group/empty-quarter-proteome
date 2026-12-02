#!/usr/bin/env python3
"""Assign the trace-gas neighbour families of the proteome paper to hydrogenase groups and CoxL forms.

Inputs (from shortlist_hydrogenase_groups.py and the existing tables):
  FAMILY_GROUPS   hyd_family_groups.tsv (typed large-subunit genes per family)
  NEAR            hyd_neighbour_groups.tsv.gz (genera in which a family lies within W genes of a typed gene of a class)
  Q3A             q3a_tracegas_unknown_neighbours.tsv (the 522 unassigned/dark families next to a trace-gas family in
                  >= 30% of their genera; 'partner' = that trace-gas family)
  TESTS           habitat_tests_by_family.tsv.gz (habitat statistics, class)
  CANDIDATES      habitat_marker_candidates.tsv.gz
  OUT_PREFIX
Outputs:
  OUT_PREFIX_q3a_groups.tsv: every q3a family with the class of its partner (if the partner is a typed large subunit:
     its majority class; otherwise the class whose typed genes the family lies nearest to in most genera) and the share
     of its genera in which it lies within 3 genes of a typed 1l, 1h, 2a, form-I CoxL gene
  OUT_PREFIX_group1l_neighbours.tsv: unassigned or dark families within 3 genes of a group-1l large subunit in >= 30%
     of their genera (and in >= 5 genera), with habitat statistics
  OUT_PREFIX_markers_groups.tsv: hydrogenase-annotated habitat marker families with their gene-level class context
Command used (2 Dec 2026, local, seconds):
  python3 shortlist_tracegas_groups.py hyd_family_groups.tsv hyd_neighbour_groups.tsv.gz $E6/q3a_tracegas_unknown_neighbours.tsv \
    results/habitat_tests_by_family.tsv.gz results/habitat_marker_candidates.tsv.gz results/shortlist/tracegas
No randomness.
"""
import sys
import numpy as np, pandas as pd

FG, NEAR, Q3A, TESTS, CAND, OUT = sys.argv[1:7]
G = pd.read_csv(FG, sep='\t').set_index('family')
N = pd.read_csv(NEAR, sep='\t')
N3 = N[N.window == 3].copy()
N3['frac'] = N3.n_genera_near / N3.n_genera
W = N3.pivot_table(index='family', columns='class', values='frac', fill_value=0)
NG = N3.pivot_table(index='family', columns='class', values='n_genera_near', fill_value=0)
Q = pd.read_csv(Q3A, sep='\t')
T = pd.read_csv(TESTS, sep='\t', low_memory=False, usecols=['family', 'cls', 'class_release', 'desc', 'pfam', 'n_species'] +
                [f'{a}_{v}{b}' for v in ['RS', 'RD', 'DS', 'km'] for a, b in [('t', ''), ('q', ''), ('t', '_tree'), ('q', '_tree')]] +
                [f'habitat_marker_{v}' for v in ['RS', 'RD', 'DS', 'km']]).set_index('family')
CL = ['1l', '1h', '2a', 'NiFe_other', 'coxL_formI', 'coxL_other']
for c in CL:
    if c not in W:
        W[c] = 0.0; NG[c] = 0
Q['partner_class'] = Q.partner.map(G['majority']).fillna('not a typed large subunit')
for c in ['1l', '1h', '2a', 'coxL_formI']:
    Q[f'frac_near_{c}'] = Q.og.map(W[c]).fillna(0).round(3)
    Q[f'genera_near_{c}'] = Q.og.map(NG[c]).fillna(0).astype(int)
best = W.loc[W.index.intersection(Q.og), CL].idxmax(axis=1)
Q['nearest_class'] = Q.og.map(best).fillna('none within 3 genes')
Q['nearest_class'] = np.where(W.reindex(Q.og)[CL].max(axis=1).fillna(0).values > 0, Q.nearest_class, 'none within 3 genes')
Q.to_csv(OUT + '_q3a_groups.tsv', sep='\t', index=False)
print('q3a families:', len(Q))
print('partner class:\n' + Q.partner_class.value_counts().to_string())
print('nearest typed class (window 3):\n' + Q.nearest_class.value_counts().to_string())

# unassigned neighbours of group 1l, from the gene-level counts (not restricted to q3a)
x = W[(W['1l'] >= 0.3)].copy(); x['genera_near_1l'] = NG.loc[x.index, '1l']; x = x[x.genera_near_1l >= 5]
x = x.join(T, how='left')
x = x[x.cls.isin(['match, no function', 'no database match'])]
x['in_q3a'] = x.index.isin(Q.og)
def mk(r):
    out = []
    for v in ['RS', 'RD', 'DS', 'km']:
        if r.get(f'habitat_marker_{v}') is True or r.get(f'habitat_marker_{v}') == 1:
            out.append(f'{v}{"+" if r[f"t_{v}"] > 0 else "-"}')
    return ','.join(out) or '-'
x['marker_for'] = x.apply(mk, axis=1)
cols = ['genera_near_1l', '1l', '1h', '2a', 'coxL_formI', 'cls', 'class_release', 'pfam', 'desc', 'n_species', 'in_q3a',
        'marker_for', 't_RS', 't_RS_tree', 't_RD', 't_RD_tree', 't_DS', 't_DS_tree', 't_km', 't_km_tree']
x = x[cols].rename(columns={'1l': 'frac_near_1l', '1h': 'frac_near_1h', '2a': 'frac_near_2a', 'coxL_formI': 'frac_near_coxL_formI'})
x.sort_values('genera_near_1l', ascending=False).to_csv(OUT + '_group1l_neighbours.tsv', sep='\t', float_format='%.3g')
print('unassigned/dark families within 3 genes of group 1l in >= 30% of genera (>= 5 genera):', len(x), 'of them in q3a:', x.in_q3a.sum())

C = pd.read_csv(CAND, sep='\t')
h = C[C.desc.str.contains('ydrogenase', na=False) & ~C.desc.str.contains('dehydrogenase', case=False, na=False) |
      C.pfam.str.contains('NiFe|HycI|HypD|HupF|HypE|HypC', na=False, regex=True)].copy()
for c in ['1l', '1h', '2a']:
    h[f'frac_near_{c}'] = h.family.map(W[c]).fillna(0).round(3)
h['own_typed_class'] = h.family.map(G['majority']).fillna('-')
h.to_csv(OUT + '_markers_groups.tsv', sep='\t', index=False)
print(h[['family', 'variable', 'direction', 'rp_q', 'site_support', 'pfam', 'own_typed_class', 'frac_near_1l', 'frac_near_1h', 'frac_near_2a']].to_string(index=False))
