#!/usr/bin/env python3
"""Gene context of the function-unassigned shortlist families, by phylum (same orientation as loci.py).

For each focal family: occurrences (focal gene copies), carrier phyla; for every position -5..+5 (oriented by the
focal strand) the most frequent Pfam architecture, its share of all occurrences, same-strand share, and the number of
phyla in which it occurs at that position; then the 'joint arrangement': occurrences carrying the most frequent
architecture at every position whose share is >= 0.3 (positions -3..+3), with the phyla in which it occurs.

Inputs: LOCI_GENES (shortlist_loci.py output) TAXONOMY SHORTLIST_TSV OUT_PREFIX
Outputs: OUT_PREFIX_positions.tsv, OUT_PREFIX_joint.tsv
Command used (Shaheen III, 2 Dec 2026):
  python3 shortlist_context.py shortlist_loci_genes.tsv.gz taxonomy_r232.tsv shortlist_stable_three_test.tsv ctx
No randomness.
"""
import sys
import pandas as pd

LO, TX, SL, OUT = sys.argv[1:5]
S = pd.read_csv(SL, sep='\t')
U = set(S[S['class'] != 'known function'].family)
L = pd.read_csv(LO, sep='\t', dtype=str).fillna('-')
L = L[L.focal_family.isin(U)].copy()
L['offset'] = L.offset.astype(int)
T = pd.read_csv(TX, sep='\t').set_index('genome').iloc[:, -1].str.split(';', expand=True)
phy = T[1].str[3:]
key = ['focal_family', 'genome', 'contig', 'focal_index']
foc = L[L.offset == 0][key + ['strand']].rename(columns={'strand': 'fs'})
L = L.merge(foc, on=key)
L['o'] = L.offset * L.fs.map({'+': 1, '-': -1})
L['same'] = L.strand == L.fs
L['phylum'] = L.genome.map(phy).fillna('?')
foc['phylum'] = foc.genome.map(phy).fillna('?')
pos_rows, joint_rows = [], []
for f, g in L.groupby('focal_family'):
    occ = foc[foc.focal_family == f]; n = len(occ)
    cons = {}
    for o in range(-5, 6):
        if o == 0:
            continue
        x = g[(g.o == o) & (g.pfam != '-')]
        if not len(x):
            continue
        vc = x.pfam.value_counts(); a = vc.index[0]; y = x[x.pfam == a]
        sh = vc.iloc[0] / n
        pos_rows.append(dict(family=f, occurrences=n, carrier_phyla=occ.phylum.nunique(), position=o, architecture=a,
                             n_with=vc.iloc[0], share=round(sh, 3), same_strand=round(y.same.mean(), 2),
                             phyla_with=y.phylum.nunique(), phyla_list=','.join(y.phylum.value_counts().index[:6])))
        if -3 <= o <= 3 and sh >= 0.3:
            cons[o] = a
    if cons:
        ok = None
        for o, a in cons.items():
            k = set(map(tuple, g[(g.o == o) & (g.pfam == a)][key].values))
            ok = k if ok is None else ok & k
        jp = occ[occ.set_index(key).index.isin(list(ok))].phylum
        joint_rows.append(dict(family=f, occurrences=n, arrangement='; '.join(f'{o:+d} {a}' for o, a in sorted(cons.items())),
                               n_joint=len(ok), phyla_joint=jp.nunique(), phyla_joint_list=','.join(f'{p}:{k}' for p, k in jp.value_counts().items())))
pd.DataFrame(pos_rows).to_csv(OUT + '_positions.tsv', sep='\t', index=False)
pd.DataFrame(joint_rows).to_csv(OUT + '_joint.tsv', sep='\t', index=False)
