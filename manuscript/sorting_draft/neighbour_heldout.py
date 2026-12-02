#!/usr/bin/env python3
"""Held-out evaluation of the functional categories called from conserved gene neighbours, with the call thresholds
frozen on a training split.
Calls: as in neighbour_round2.py (neighbours within three genes in at least three genera; weight of a neighbour = share
of the genera of the focal family in which it is adjacent; weights summed per COG category of the neighbours; the call
is the category with the largest sum f, agreement = its share of the total).
Two thresholds are chosen on the training part only, from a grid of weights f (0.5 to 4) and agreements (0.5 to 1):
the rule with the largest number of calls among those with a training precision of at least 0.60 (permissive) and of
at least 0.75 (strict). The published rules (f >= 1, agreement >= 0.7; f >= 2, agreement >= 0.9) are evaluated as well.
(1) Hold-out by family: test families (assigned category) are grouped by gene neighbourhood (a family is joined to
    its strongest neighbour when that neighbour is also a test family; connected groups) and the groups are split at
    random into halves (20 splits); thresholds are chosen on one half and applied to the other.
(2) Hold-out by lineage: neighbours counted in two disjoint halves of the phyla (neighbours_by_lineage.py, groups A
    and B); thresholds are chosen on calls from half A and evaluated on calls from half B, and vice versa.
(3) Both: thresholds chosen on half-A calls of the training families, evaluated on half-B calls of the held-out
    families (and vice versa), 20 splits.
Precision per predicted category is reported on the held-out part (counts summed over splits and directions; the
per-evaluation columns divide by their number).
Usage: neighbour_heldout.py OG_ANNOT OG_NEIGHBOURS NB_LINEAGE_NEIGHBOURS OUT_PREFIX"""
import sys, numpy as np, pandas as pd
AN, NB, NL, OUT = sys.argv[1:5]
A = pd.read_csv(AN, sep='\t', dtype=str).fillna('-'); A.columns = ['og', 'dark', 'n_genera', 'cog', 'ko', 'pfam', 'desc0', 'desc']; A = A.set_index('og')
cat = A.cog.str[0].where(~A.cog.isin(['-', '', 'S']), None)
single = A.cog.str.len() == 1                                     # test families carry a single COG category
cls = pd.Series(np.where(A.dark == '1', 'dark', np.where(cat.isna(), 'unassigned', 'known')), index=A.index)
def calls(N):
    X = N[(N.n_genera >= 5) & (N.n_genera_adjacent >= 3)].copy(); X['w'] = X.n_genera_adjacent / X.n_genera; X['pcat'] = X.partner.map(cat)
    X = X.dropna(subset=['pcat']); v = X.groupby(['og', 'pcat']).w.sum().reset_index(); v['share'] = v.w / v.groupby('og').w.transform('sum')
    b = v.sort_values('w', ascending=False).drop_duplicates('og').set_index('og').rename(columns={'w': 'f'})
    b['true'] = cat.reindex(b.index); b['cls'] = cls.reindex(b.index); b['single'] = single.reindex(b.index).fillna(False); return b
N = pd.read_csv(NB, sep='\t'); Ball = calls(N)
known = Ball[(Ball.cls == 'known') & Ball.single].copy(); known['ok'] = known.pcat == known.true
print('test families with a neighbour call', len(known), flush=True)
# neighbourhood groups: union of each test family with its strongest neighbour if that neighbour is a test family
par = {o: o for o in known.index}
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
top = N[(N.n_genera >= 5) & (N.n_genera_adjacent >= 3)].sort_values('n_genera_adjacent', ascending=False).drop_duplicates('og')
for o, p in zip(top.og, top.partner):
    if o in par and p in par: par[find(o)] = find(p)
grp = pd.Series({o: find(o) for o in known.index}); gs = grp.value_counts()
print(f'neighbourhood groups {len(gs)}; largest {gs.iloc[0]}; families in groups of >1: {(grp.map(gs) > 1).sum()}', flush=True)
FG = [0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4]; SG = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
def choose(K, target):
    best = None
    for f in FG:
        for s in SG:
            m = (K.f >= f) & (K.share >= s)
            if m.sum() < 50: continue
            p = K.ok[m].mean()
            if p >= target and (best is None or m.sum() > best[2]): best = (f, s, int(m.sum()), p)
    return best
RULES = {'permissive': 0.60, 'strict': 0.75}; FIXED = {'permissive': (1, .7), 'strict': (2, .9)}
rows = []; percat = []
def evaluate(scheme, split, train, test, unassigned):
    for lab, tgt in RULES.items():
        ch = choose(train, tgt)
        for kind, (f, s) in (('chosen', ch[:2]), ('published', FIXED[lab])):
            m = (test.f >= f) & (test.share >= s); X = test[m]; p = X.true.value_counts(normalize=True)
            U = unassigned[(unassigned.f >= f) & (unassigned.share >= s)]
            rows.append(dict(scheme=scheme, split=split, rule=lab, thresholds=kind, f=f, share=s, train_n=int(((train.f >= f) & (train.share >= s)).sum()),
                             train_precision=float(train.ok[(train.f >= f) & (train.share >= s)].mean()), test_n=len(X), test_precision=float(X.ok.mean()),
                             most_frequent=float(p.iloc[0]) if len(p) else np.nan, unassigned_calls=len(U)))
            if kind == 'chosen':
                for c, g in X.groupby('pcat'): percat.append(dict(scheme=scheme, rule=lab, category=c, called=len(g), correct=int(g.ok.sum()), unassigned_calls=int((U.pcat == c).sum())))
rng = np.random.default_rng(23); Uall = Ball[Ball.cls == 'unassigned']
G = gs.index.to_numpy()
for sp in range(20):
    h = pd.Series(rng.integers(0, 2, len(G)), index=G); half = grp.map(h)
    for a in (0, 1): evaluate('family', sp, known[half == a], known[half != a], Uall)
# lineage halves
L = pd.read_csv(NL, sep='\t'); CL = {}
for g in ('A', 'B'):
    b = calls(L[L.group == g]); k = b[(b.cls == 'known') & b.single].copy(); k['ok'] = k.pcat == k.true; CL[g] = (k, b[b.cls == 'unassigned'])
for tr, te in (('A', 'B'), ('B', 'A')): evaluate('lineage', f'{tr}->{te}', CL[tr][0], CL[te][0], CL[te][1])
for sp in range(20):
    h = pd.Series(rng.integers(0, 2, len(G)), index=G)
    for tr, te in (('A', 'B'), ('B', 'A')):
        ktr = CL[tr][0]; kte = CL[te][0]
        htr = grp.reindex(ktr.index).map(h); hte = grp.reindex(kte.index).map(h)
        evaluate('lineage_and_family', f'{sp}:{tr}->{te}', ktr[htr == 0], kte[hte == 1], CL[te][1])
R = pd.DataFrame(rows); R.to_csv(OUT + '_splits.tsv', sep='\t', index=False, float_format='%.4g')
S = R.groupby(['scheme', 'rule', 'thresholds']).agg(n=('test_n', 'median'), precision=('test_precision', 'mean'), p_lo=('test_precision', 'min'), p_hi=('test_precision', 'max'),
                                                     most_frequent=('most_frequent', 'mean'), f=('f', lambda x: x.mode().iloc[0]), share=('share', lambda x: x.mode().iloc[0]),
                                                     unassigned=('unassigned_calls', 'median')).reset_index()
print(S.round(3).to_string(index=False)); S.to_csv(OUT + '_summary.tsv', sep='\t', index=False, float_format='%.4g')
P = pd.DataFrame(percat).groupby(['scheme', 'rule', 'category']).sum(numeric_only=True).reset_index(); P['precision'] = P.correct / P.called
ne = R[R.thresholds == 'chosen'].groupby(['scheme', 'rule']).size(); P['evaluations'] = [ne[(a, b)] for a, b in zip(P.scheme, P.rule)]
P['called_per_evaluation'] = P.called / P.evaluations; P['unassigned_per_evaluation'] = P.unassigned_calls / P.evaluations
for (sc, ru), g in P[P.called >= 20].groupby(['scheme', 'rule']):
    print(f'{sc} {ru}: held-out precision weighted by the categories called for function-unassigned families {(g.precision * g.unassigned_calls).sum() / g.unassigned_calls.sum():.3f}')
P.to_csv(OUT + '_precision_by_category.tsv', sep='\t', index=False, float_format='%.4g')
print(P[(P.scheme == 'family')].sort_values(['rule', 'called'], ascending=[True, False]).round(3).to_string(index=False))
print(P[(P.scheme == 'lineage_and_family')].sort_values(['rule', 'called'], ascending=[True, False]).round(3).to_string(index=False))
