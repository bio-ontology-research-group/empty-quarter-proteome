"""Independent P078 check. Run from tests/P078 with python3."""
import gzip
from collections import Counter
from functools import lru_cache
from math import sqrt
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

aa = 'ACDEFGHIKLMNPQRSTVWY'
aligner = Align.PairwiseAligner(mode='global', open_gap_score=-11, extend_gap_score=-1,
                                substitution_matrix=substitution_matrices.load('BLOSUM62'))
@lru_cache(None)
def properties(s):
    return aligner.score(s, s), Counter(s)

def compare(a, b):
    # All fragments have length 150 so squared count distance preserves ranking.
    sa, x = properties(a)
    sb, y = properties(b)
    score = aligner.score(a, b) / sqrt(sa*sb)
    return score, -sum((x[k]-y[k])**2 for k in aa)

def credit(scores, focal):
    top = max(scores)
    return float(scores[focal] == top) / scores.count(top)

toy = aa*7 + aa[:10]
assert compare(toy, toy) == (1, 0)
assert credit([compare(x, toy)[1] for x in [toy, toy[::-1]]], 0) == 0.5
assert credit([compare(x, toy)[0] for x in [toy, toy[::-1]]], 0) == 1

d = pd.read_table('../P053/targets').set_index('gene_n')
assert d.index.is_unique
seq = {}
with gzip.open('../P053/members.gz','rt') as fh:
    for r in SeqIO.parse(fh, 'fasta'):
        if r.id not in d.index or not len(r.seq):
            continue
        assert r.id not in seq
        s = str(r.seq).removesuffix('*')
        if 'partial=00' in r.description.split(';'):
            if len(s)>=300 and set(s)<=set(aa):
                seq[r.id] = s
bad = set(d.loc[~d.index.isin(seq),'g'])
print('excluded', sorted(bad))
d = d[~d.g.isin(bad)]
sizes = d.groupby('order').g.nunique()
print(sizes, 'retained candidates', len(d))
assert sizes.sum()>=25 and (sizes>=2).sum()>=4
assert d.groupby('g').f.sum().eq(1).all()
family = pd.read_table('../P052/copies.tsv').query('hit==1').set_index('gene_n').loc[d.index,'family_n']
common = family[d.f].mode().item()
tax = pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv', index_col='genome')
columns = ['N', 'Ncomp', 'C', 'Ccomp', 'chance']

def evaluate(group):
    g, order = group.iloc[0][['g','order']]
    ref = d.index[d.f & d.order.ne(order)]
    info = tax.loc[g]
    row = dict(g=g, order=order, genus=info.canonical_gtdb_r232_classification.split(';')[5],
               quality=info.checkm_completeness>=90 and info.contamination<=5)
    scores = {}
    for end, region in [('N',slice(150)), ('C',slice(-150,None))]:
        dropped = 0
        for gene in group.index:
            pairs = [compare(seq[gene][region], seq[r][region]) for r in ref]
            eligible = [pair for pair in pairs if pair[0]<0.90]
            assert eligible
            dropped += len(pairs)-len(eligible)
            scores[gene,end], scores[gene,end+'comp'] = map(max, zip(*eligible))
        row[end+'drop'] = dropped
    result = []
    for restricted, test in [(False, group), (True, group.loc[family.loc[group.index]==common])]:
        if not test.f.any() or len(test)<2:
            continue
        focal = list(test.f).index(True)
        values = {k:credit([scores[i,k] for i in test.index],focal) for k in columns[:-1]}
        result.append(dict(row, **values, restricted=restricted, chance=1/len(test)))
    return result

groups = list(d.groupby('g'))
print('pilot', evaluate(groups[0][1]))
allrows = pd.DataFrame([row for _,group in groups for row in evaluate(group)])
primary = allrows[~allrows.restricted]
print('removed pairs', primary[['Ndrop','Cdrop']].sum())
def report(title, x):
    print(title,len(x),'genomes',x.genus.nunique(),'genera')
    fold = x.groupby('order')[columns].mean()
    print(fold.assign(genomes=x.groupby('order').size()).to_string())
    print('macro',fold.mean().to_dict())
    return fold

fold = report('primary',primary)
for end in 'NC':
    assert fold[end].mean()>=.8 and (fold[end]>fold.chance).all()
    assert all((fold[end]-fold[control]).mean()>=.15 for control in ['chance',end+'comp'])
print('omitted fold means')
print(pd.DataFrame({i:fold.drop(i).mean() for i in fold.index}).T.to_string())
print('genus equal',primary.groupby(['order','genus'])[columns].mean().groupby(level=0).mean().mean())
report('high quality',primary[primary.quality])
report('common family', allrows[allrows.restricted])
