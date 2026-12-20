#!/usr/bin/env python3
"""Supplementary LaTeX table of the 40 function-unassigned stable three-test markers (45 family-variable rows).

Inputs: shortlist_stable_three_test.tsv and shortlist_unassigned_literature.tsv (both in results/shortlist)
Output: shortlist_unassigned_40.tex (booktabs; overwrites the first version written by shortlist_table.py)
Columns: module, variable and direction, t of screen, tree test and robust permutation test, share of site draws,
species (phyla), domain (Pfam/TIGRFAM 2026 search of the representative), literature class
(i function proposed in the literature, ii domain known without functional study, iii no domain).
Command used: python3 shortlist_tex.py results/shortlist
"""
import sys, os
import pandas as pd

D = sys.argv[1]
s = pd.read_csv(os.path.join(D, 'shortlist_stable_three_test.tsv'), sep='\t')
L = pd.read_csv(os.path.join(D, 'shortlist_unassigned_literature.tsv'), sep='\t').set_index('family')
u = s[s['class'] != 'known function'].copy()
short = {'RS': 'R/S', 'RD': 'R/D', 'DS': 'D/S', 'km': 'km'}
end = {'+': {'RS': 'R', 'RD': 'R', 'DS': 'D', 'km': 'east'}, '-': {'RS': 'S', 'RD': 'D', 'DS': 'S', 'km': 'west'}}
def dom(f):
    d = L.at[f, 'pfam_tigrfam_2026']
    if d.startswith('none'):
        return '--'
    first = [x.split(' ')[0] for x in d.split(', ') if not x.startswith('TIGR')]
    return (first[0] if first else d.split(' ')[0]).replace('_', '\\_')
u['vk'] = u.variable.map({'RS': 0, 'RD': 1, 'DS': 2, 'km': 3})
u = u.sort_values(['vk', 'direction', 'screen_t'], key=lambda x: x if x.name != 'screen_t' else -x.abs())
lines = ['\\begin{table}[p]', '\\centering\\scriptsize',
         '\\caption{Function-unassigned habitat markers supported by the screen, the tree test and the robust permutation test '
         'for the same variable and direction, and returned by both of the first two tests in at least 90\\% of 100 draws of sites '
         '(40 families, 45 family--variable pairs). Variable: R/S root-adjacent against surface, R/D root-adjacent against '
         'subsurface, km position on the west--east transect; in brackets the compartment (R root-adjacent, S surface, D subsurface) '
         'or end of the transect where carriers are more frequent. Module: families whose carrier sets overlap (Jaccard index '
         '$\\geq 0.3$, single linkage); the 40 families form 38 modules. Domain: Pfam or TIGRFAM match of the representative '
         '($E\\leq10^{-3}$). Lit.: i, a function has been proposed in the literature; ii, domain known without a functional study; '
         'iii, no domain.}',
         '\\label{tab:shortlist}', '\\begin{tabular}{@{}llrrrrll@{}}', '\\toprule',
         'Module & Variable & \\multicolumn{3}{c}{$t$: screen, tree, permutation} & Sites & Species (phyla) & Domain (Lit.)\\\\',
         '\\midrule']
for _, r in u.iterrows():
    lines.append(f'{r.cooc_group} & {short[r.variable]} ({end[r.direction][r.variable]}) & {r.screen_t:.1f} & {r.tree_t:.1f} & '
                 f'{r.rp_t:.1f} & {r.site_support * 100:.0f}\\% & {r.species} ({r.phyla}) & {dom(r.family)} ({L.at[r.family, "lit_class"]})\\\\')
lines += ['\\bottomrule', '\\end{tabular}', '\\end{table}']
open(os.path.join(D, 'shortlist_unassigned_40.tex'), 'w').write('\n'.join(lines) + '\n')
print(len(u), 'rows')
