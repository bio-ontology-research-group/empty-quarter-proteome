import os
#!/usr/bin/env python3
"""Neighbour-based category calls from disjoint sets of lineages (output of neighbours_by_lineage.py).
(1) accuracy of the rule within each lineage group; (2) for families present in both halves of the phyla, agreement of
the category called independently from each half, for test families and for function-unassigned families;
(3) accuracy in one half of calls restricted to families whose call threshold was met in the other half."""
import pandas as pd, numpy as np
E6 = os.path.join(os.environ.get('ARCHIVE_INPUT','inputs'),'')
A = pd.read_csv(E6 + 'og_annot.tsv.gz', sep='\t', dtype=str).fillna('-'); A.columns = ['og', 'dark', 'n_genera', 'cog', 'ko', 'pfam', 'desc0', 'desc']; A = A.set_index('og')
cat = A.cog.str[0].where(~A.cog.isin(['-', '', 'S']), None)
cls = pd.Series(np.where(A.dark == '1', 'dark', np.where(cat.isna(), 'unassigned', 'known')), index=A.index)
N = pd.read_csv('nb.neighbours.tsv.gz', sep='\t'); G = pd.read_csv('nb.groups.tsv', sep='\t')
print(G.groupby('half').genera.agg(['size', 'sum']).to_string())
def calls(grp):
    X = N[(N.group == grp) & (N.n_genera >= 5) & (N.n_genera_adjacent >= 3)].copy(); X['f'] = X.n_genera_adjacent / X.n_genera; X['pcat'] = X.partner.map(cat); X = X.dropna(subset=['pcat'])
    v = X.groupby(['og', 'pcat']).f.sum().reset_index(); v['share'] = v.f / v.groupby('og').f.transform('sum')
    b = v.sort_values('f', ascending=False).drop_duplicates('og').set_index('og'); b['true'] = cat.reindex(b.index); b['cls'] = cls.reindex(b.index); return b
rules = {'permissive': (1, .7), 'strict': (2, .9)}; C = {g: calls(g) for g in N.group.unique()}
print('\naccuracy on test families within each lineage group (n, accuracy, most frequent category share)')
for g, b in C.items():
    line = f'{g:22s}'
    for lab, (f, s) in rules.items():
        k = b[(b.cls == 'known') & (b.f >= f) & (b.share >= s)]; line += f'  {lab}: {len(k):6d} {(k.pcat == k.true).mean():.3f} {k.true.value_counts(normalize=True).iloc[0]:.3f}'
    print(line)
a, b = C['A'], C['B']
for lab, (f, s) in rules.items():
    sa = a[(a.f >= f) & (a.share >= s)]; sb = b[(b.f >= f) & (b.share >= s)]; j = sa.join(sb, lsuffix='_a', rsuffix='_b', how='inner')
    for c in ['known', 'unassigned', 'dark']:
        x = j[j.cls_a == c]
        if len(x): print(f'{lab}, {c}: called in both halves {len(x)}; same category {(x.pcat_a == x.pcat_b).mean():.3f}' + (f'; correct in A {(x.pcat_a == x.true_a).mean():.3f}, in B {(x.pcat_b == x.true_a).mean():.3f}; correct when both agree {(x.pcat_a == x.true_a)[x.pcat_a == x.pcat_b].mean():.3f}' if c == 'known' else ''))
    # transfer: families called in A; the category called in A scored against the truth, restricted to families whose carriers are mostly in B phyla is not defined; instead score B calls for families also present in A
    ka = sa[sa.cls == 'known']; kb = sb[sb.cls == 'known']
    print(f'{lab}: accuracy half A {(ka.pcat == ka.true).mean():.3f} (n {len(ka)}), half B {(kb.pcat == kb.true).mean():.3f} (n {len(kb)})')
    # expected agreement if calls were independent given category frequencies
    x = j[j.cls_a == 'known']; pa = x.pcat_a.value_counts(normalize=True); pb = x.pcat_b.value_counts(normalize=True); print(f'   agreement expected by chance {(pa * pb.reindex(pa.index).fillna(0)).sum():.3f}')
