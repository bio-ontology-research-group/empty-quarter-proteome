#!/usr/bin/env python3
"""Shortlist of stable three-test habitat markers.

Definition (reproduces 155 families, 40 of them function-unassigned, from the candidates table):
  rows of habitat_marker_candidates.tsv.gz (already: screen q < 0.05 and tree q < 0.05, same variable and sign)
  with rp_q < 0.05 and sign(rp_t) == sign(screen_t)        (robust permutation test, same variable and sign)
  and site_support >= 0.90                                  (share of 100 site draws in which screen AND tree test
                                                            returned the family; = site_both_<variable>)
  'function-unassigned' = class != 'known function' (all 40 are 'match, no function').

Per row (family x variable): habitat variable and direction in words; t and q of screen, within-genus t, tree t and
q, robust-permutation t and q; site and block support; t and q on chimerism-passing genomes (t_<v>_pass, q_<v>_pass of
habitat_tests_by_family) and whether that keeps q < 0.05 with the same sign; carriers (species, genera, families,
phyla, main phylum and its share); annotation class in the analysis (cls) and in the public release (class_release);
eggNOG description, COG, KEGG, Pfam of the family and the Bakta product of the representative gene; neighbour-based
category call (pcat, weight f, agreement share; 'strict' = f >= 2 and share >= 0.9, 'permissive' = f >= 1 and
share >= 0.7, as in neighbour_validation.py); the three strongest conserved neighbours (og_neighbours: genera in
which the two families lie within three genes, divided by the genera of the focal family); the most frequent Pfam
architecture at the gene positions -2..+2 (oriented by the focal strand; share of all occurrences), from the
loci table of shortlist_loci.py; and a co-occurrence group: families of the shortlist whose carrier-species sets
have Jaccard >= 0.3, joined by single linkage (group ids M01.. by size, singletons get their own id).

Inputs (positional):
  CANDIDATES TESTS NEIGHBOUR_CALLS OG_NEIGHBOURS OG_ANNOT OG_BY_SPECIES TAXONOMY LOCI_GENES OUT_DIR
Outputs in OUT_DIR:
  shortlist_stable_three_test.tsv, shortlist_unassigned_40.tex, shortlist_context_by_position.tsv (per family and
  position -5..+5: most frequent architecture, its share and same-strand share), shortlist_counts.txt
Command used (2 Dec 2026, local):
  python3 shortlist_table.py results/habitat_marker_candidates.tsv.gz results/habitat_tests_by_family.tsv.gz \
    results/neighbour_calls_by_family.tsv.gz $E6/og_neighbours.tsv.gz $E6/og_annot.tsv.gz $E6/og_by_species.tsv.gz \
    $E6/taxonomy_r232.tsv shortlist_loci_genes.tsv.gz results/shortlist
  (E6 = hypothesis-tests-20261112/fable-pilots/explore6; shortlist_loci_genes.tsv.gz from shortlist_loci.py)
No randomness.
"""
import sys, os, gzip, collections
import numpy as np, pandas as pd

CAND, TESTS, NCALL, ONB, OANN, OBS, TAX, LOCI, OUT = sys.argv[1:10]
os.makedirs(OUT, exist_ok=True)
VAR = {'RS': ('root-adjacent vs surface', 'more in root-adjacent', 'more in surface'),
       'RD': ('root-adjacent vs subsurface', 'more in root-adjacent', 'more in subsurface'),
       'DS': ('subsurface vs surface', 'more in subsurface', 'more in surface'),
       'km': ('west-east transect', 'more towards the east', 'more towards the west')}

c = pd.read_csv(CAND, sep='\t')
sel = (c.rp_q < 0.05) & (np.sign(c.rp_t) == np.sign(c.screen_t)) & (c.site_support >= 0.9)
s = c[sel].copy()
log = []
log.append(f'candidate rows {len(c)}, families {c.family.nunique()}')
three = (c.rp_q < 0.05) & (np.sign(c.rp_t) == np.sign(c.screen_t))
log.append(f'three-test rows {three.sum()}, families {c[three].family.nunique()}, unassigned families '
           f'{c[three & (c["class"] != "known function")].family.nunique()}')
log.append(f'stable three-test rows {len(s)}, families {s.family.nunique()}, unassigned families '
           f'{s[s["class"] != "known function"].family.nunique()} (unassigned rows {(s["class"] != "known function").sum()})')

T = pd.read_csv(TESTS, sep='\t', low_memory=False).set_index('family')
fams = set(s.family)
s['habitat'] = s.variable.map(lambda v: VAR[v][0])
s['direction_words'] = [VAR[v][1] if d == '+' else VAR[v][2] for v, d in zip(s.variable, s.direction)]
s['pass_t'] = [T.at[f, f't_{v}_pass'] for f, v in zip(s.family, s.variable)]
s['pass_q'] = [T.at[f, f'q_{v}_pass'] for f, v in zip(s.family, s.variable)]
s['pass_keeps'] = (s.pass_q < 0.05) & (np.sign(s.pass_t) == np.sign(s.screen_t))
s['class_release'] = s.family.map(T['class_release'])
s['ko'] = s.family.map(T['ko'])
s['n_genes'] = s.family.map(T['n_genes'])

N = pd.read_csv(NCALL, sep='\t').set_index('og')
s['nb_call'] = s.family.map(N['pcat'])
s['nb_weight'] = s.family.map(N['f']).round(2)
s['nb_agreement'] = s.family.map(N['share']).round(2)
s['nb_rule'] = np.where((s.nb_weight >= 2) & (s.nb_agreement >= 0.9), 'strict',
                        np.where((s.nb_weight >= 1) & (s.nb_agreement >= 0.7), 'permissive',
                                 np.where(s.nb_call.notna(), 'below threshold', 'none')))

A = pd.read_csv(OANN, sep='\t').fillna('-')
A.columns = ['og','dark','n_genera','cog','ko','pfam','desc0','desc']
A = A.set_index('og')
nb = pd.read_csv(ONB, sep='\t')
nb = nb[nb.og.isin(fams)].copy()
nb['frac'] = nb.n_genera_adjacent / nb.n_genera
nb = nb.sort_values(['og', 'frac'], ascending=[True, False])
def lab(o):
    if o not in A.index:
        return '?'
    r = A.loc[o]
    p = r.pfam if r.pfam != '-' else ''
    d = r.desc if isinstance(r.desc, str) else '-'
    return (p + ' | ' if p else '') + d[:60]
top = {}
for o, g in nb.groupby('og'):
    top[o] = '; '.join(f'{lab(p)} ({k}/{n} genera)' for p, k, n in zip(g.partner.head(3), g.n_genera_adjacent.head(3), g.n_genera.head(3)))
s['top_neighbours'] = s.family.map(top).fillna('-')

# carrier sets and co-occurrence groups
sp = {}
for l in gzip.open(OBS, 'rt'):
    o, d, x = l.rstrip('\n').split('\t')
    if o in fams:
        sp[o] = set(x.split(','))
fl = sorted(fams)
par = {f: f for f in fl}
def find(a):
    while par[a] != a:
        par[a] = par[par[a]]; a = par[a]
    return a
for i, a in enumerate(fl):
    for b in fl[i + 1:]:
        A_, B_ = sp[a], sp[b]
        if len(A_ & B_) / len(A_ | B_) >= 0.3:
            par[find(a)] = find(b)
grp = collections.defaultdict(list)
for f in fl:
    grp[find(f)].append(f)
order = sorted(grp.values(), key=lambda g: (-len(g), g[0]))
gid = {}
for k, g in enumerate(order, 1):
    for f in g:
        gid[f] = f'M{k:02d}'
s['cooc_group'] = s.family.map(gid)
s['cooc_group_size'] = s.cooc_group.map(collections.Counter(gid.values()))
log.append(f'co-occurrence groups among the {len(fams)} families: {len(order)} (multi-family groups '
           f'{sum(len(g) > 1 for g in order)}, largest {max(len(g) for g in order)})')
un = s[s['class'] != 'known function']
log.append(f'co-occurrence groups among the {un.family.nunique()} unassigned families: {un.cooc_group.nunique()}')
# groups counting the unassigned families only among themselves
ul = sorted(un.family.unique()); par2 = {f: f for f in ul}
def find2(a):
    while par2[a] != a:
        par2[a] = par2[par2[a]]; a = par2[a]
    return a
for i, a in enumerate(ul):
    for b in ul[i + 1:]:
        if len(sp[a] & sp[b]) / len(sp[a] | sp[b]) >= 0.3:
            par2[find2(a)] = find2(b)
log.append(f'modules among the unassigned families alone (Jaccard >= 0.3, single linkage): {len(set(find2(f) for f in ul))}')

# gene context from the loci table
cols = ['focal_family', 'genome', 'contig', 'focal_index', 'offset', 'index', 'start', 'end', 'strand', 'gene',
        'family', 'dark', 'product', 'eggnog_og', 'cog', 'ko', 'pfam', 'desc']
L = pd.read_csv(LOCI, sep='\t', dtype=str).fillna('-')
assert list(L.columns) == cols
L['offset'] = L.offset.astype(int)
foc = L[L.offset == 0][['focal_family', 'genome', 'contig', 'focal_index', 'strand', 'gene', 'product']].rename(
    columns={'strand': 'fs', 'gene': 'fgene', 'product': 'fproduct'})
L = L.merge(foc[['focal_family', 'genome', 'contig', 'focal_index', 'fs']], on=['focal_family', 'genome', 'contig', 'focal_index'])
L['o'] = L.offset * L.fs.map({'+': 1, '-': -1})
L['same'] = L.strand == L.fs
nocc = foc.groupby('focal_family').size()
prod = {}
for f, g in foc.groupby('focal_family'):
    r = g[g.fgene == f]
    prod[f] = r.fproduct.iloc[0] if len(r) else g.fproduct.value_counts().index[0]
s['rep_product'] = s.family.map(prod)
s['occurrences'] = s.family.map(nocc)
missing = sorted(fams - set(nocc.index))
if missing: raise ValueError(f'Stable families missing locus evidence: {missing}')
ctx_rows = []
ctx = {}
for f, g in L.groupby('focal_family'):
    n = nocc[f]; parts = []
    for o in range(-5, 6):
        x = g[(g.o == o) & (g.pfam != '-')]
        if not len(x):
            continue
        vc = x.pfam.value_counts(); a = vc.index[0]
        sh = vc.iloc[0] / n; ss = x[x.pfam == a].same.mean()
        ctx_rows.append(dict(family=f, position=o, architecture=a, occurrences=n, share=round(sh, 3), same_strand=round(ss, 2)))
        if o != 0 and -2 <= o <= 2 and sh >= 0.2:
            parts.append(f'{o:+d} {a} {sh:.0%}')
    ctx[f] = '; '.join(parts) if parts else '-'
s['context_pm2'] = s.family.map(ctx)
pd.DataFrame(ctx_rows).to_csv(os.path.join(OUT, 'shortlist_context_by_position.tsv'), sep='\t', index=False)

keep = ['family', 'cooc_group', 'cooc_group_size', 'variable', 'habitat', 'direction', 'direction_words',
        'screen_t', 'screen_q', 'genus_t', 'tree_t', 'tree_q', 'rp_t', 'rp_q', 'site_support', 'block_support',
        'pass_t', 'pass_q', 'pass_keeps', 'species', 'genera', 'families', 'phyla', 'top_phylum', 'top_phylum_share',
        'occurrences', 'n_genes', 'class', 'class_release', 'desc', 'rep_product', 'pfam', 'cog', 'ko',
        'nb_call', 'nb_weight', 'nb_agreement', 'nb_rule', 'context_pm2', 'top_neighbours']
s = s[keep].sort_values(['class', 'variable', 'screen_t'], key=lambda x: x if x.name != 'screen_t' else -x.abs())
s.to_csv(os.path.join(OUT, 'shortlist_stable_three_test.tsv'), sep='\t', index=False, float_format='%.4g')
log.append(f'rows keeping q < 0.05 and sign on chimerism-passing genomes: {s.pass_keeps.sum()} of {len(s)}; '
           f'unassigned {s[s["class"] != "known function"].pass_keeps.sum()} of {(s["class"] != "known function").sum()}')
log.append('rows by variable and direction:\n' + s.groupby(['variable', 'direction']).size().to_string())
log.append('unassigned rows by variable and direction:\n' + un.groupby(['variable', 'direction']).size().to_string())
log.append('release class of the unassigned rows: ' + str(s[s['class'] != 'known function'].class_release.value_counts().to_dict()))
log.append('neighbour rule of the unassigned rows: ' + str(s[s['class'] != 'known function'].nb_rule.value_counts().to_dict()))

# LaTeX: the unassigned rows
def tex(x):
    return str(x).replace('_', '\\_').replace('%', '\\%').replace('&', '\\&').replace('#', '\\#')
u = s[s['class'] != 'known function'].copy()
short = {'RS': 'R/S', 'RD': 'R/D', 'DS': 'D/S', 'km': 'km'}
lines = ['\\begin{table}[p]', '\\centering\\scriptsize',
         '\\caption{Function-unassigned habitat markers supported by the screen, the tree test and the robust permutation '
         'test for the same variable and direction, and by both of the first two tests in at least 90\\% of 100 draws of sites. '
         'Variable: R/S root-adjacent against surface, R/D root-adjacent against subsurface, D/S subsurface against surface, '
         'km position on the transect; direction gives the compartment or end of the transect where carriers are more '
         'frequent. Module: families whose carrier sets overlap (Jaccard index $\\geq 0.3$, single linkage). '
         'Call: category from gene neighbours (COG letter; * permissive rule). Domain: Pfam architecture of the family.}',
         '\\label{tab:shortlist}',
         '\\begin{tabular}{@{}llrrrrlll@{}}', '\\toprule',
         'Module & Variable & $t$ screen & $t$ tree & $t$ perm. & Sites & Species (phyla) & Domain & Call\\\\', '\\midrule']
for _, r in u.sort_values(['cooc_group', 'variable']).iterrows():
    d = {'+': {'RS': 'R', 'RD': 'R', 'DS': 'D', 'km': 'east'}, '-': {'RS': 'S', 'RD': 'D', 'DS': 'S', 'km': 'west'}}[r.direction][r.variable]
    dom = r.pfam if r.pfam != '-' else '--'
    call = (r.nb_call + ('*' if r.nb_rule in ('strict', 'permissive') else '')) if isinstance(r.nb_call, str) else '--'
    lines.append(f'{r.cooc_group} & {short[r.variable]} ({d}) & {r.screen_t:.1f} & {r.tree_t:.1f} & {r.rp_t:.1f} & '
                 f'{r.site_support * 100:.0f}\\% & {r.species} ({r.phyla}) & {tex(dom)[:34]} & {tex(call)}\\\\')
lines += ['\\bottomrule', '\\end{tabular}', '\\end{table}']
open(os.path.join(OUT, 'shortlist_unassigned_40.tex'), 'w').write('\n'.join(lines) + '\n')
open(os.path.join(OUT, 'shortlist_counts.txt'), 'w').write('\n'.join(log) + '\n')
print('\n'.join(log))
