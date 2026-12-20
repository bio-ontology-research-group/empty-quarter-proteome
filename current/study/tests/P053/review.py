"""Independent check from P052 calls, member FASTA and P050 orders."""
from collections import defaultdict, Counter
from csv import DictReader
from gzip import open as gzopen
from math import sqrt, dist, log
from pathlib import Path
from statistics import mean
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio import SeqIO

root = Path(__file__).resolve().parent
def table(path):
    with (root/path).open() as f:
        yield from DictReader(f, delimiter='\t')

order = {}
for r in table('../P050/audit.tsv'):
    assert order.setdefault(r['genome'], r['order']) == r['order']
groups = defaultdict(list)
for r in table('../P052/copies.tsv'):
    if r['strict']=='1.0':
        groups[r['g']].append((r['f']=='True', r['gene_n']))
groups = {g: [s for _,s in sorted(rows, reverse=True)] for g,rows in groups.items()
          if len(rows)>1 and sum(f for f,s in rows)==1}
ids = [s for group in groups.values() for s in group]
assert len(ids)==len(set(ids))==216 and len(groups)==35
aa = 'ACDEFGHIKLMNPQRSTVWY'
seq = {}
with gzopen(root/'members.gz','rt') as f:
    for r in SeqIO.parse(f,'fasta'):
        if r.id in ids and r.seq:
            assert r.id not in seq
            s = str(r.seq).removesuffix('*')
            if 'partial=00;' in r.description and s and set(s)<=set(aa):
                seq[r.id]=s
print('Excluded ids',sorted(set(ids)-seq.keys()))
groups={g:rows for g,rows in groups.items() if all(s in seq for s in rows)}
print('Retained',len(groups),sum(map(len,groups.values())),Counter(order[g] for g in groups))
align=PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),
                      open_gap_score=-11,extend_gap_score=-1)
norm={i:sqrt(align.score(s,s)) for i,s in seq.items()}
freq={i:[s.count(c)/len(s) for c in aa] for i,s in seq.items()}
joint={i:v+[log(len(seq[i]))] for i,v in freq.items()}
def scores(i,j):
    return (align.score(seq[i],seq[j])/(norm[i]*norm[j]),
            -abs(len(seq[i])-len(seq[j])),-dist(freq[i],freq[j]),-dist(joint[i],joint[j]))
def credit(column):
    return (column[0]==max(column))/column.count(max(column))
assert credit([1,1,0])==.5 and credit([1,0])==1
def average(rows):
    return tuple(map(mean,zip(*rows)))
for cutoff in [.90,.80]:
    folds=defaultdict(list)
    removed=0
    for g,rows in groups.items():
        ref=[v[0] for h,v in groups.items() if order[g]!=order[h]]
        best=[]
        for i in rows:
            keep=[x for j in ref if (x:=scores(i,j))[0]<cutoff]
            removed+=len(ref)-len(keep)
            assert keep
            best.append(tuple(map(max,zip(*keep))))
        folds[order[g]].append(tuple(map(credit,zip(*best)))+(1/len(rows),))
    print('cutoff',cutoff,'removed',removed,'alignment length composition joint chance')
    values=[average(v) for v in folds.values()]
    for k,row in zip(folds,values):
        print(k,len(folds[k]),*row)
    print('Macro',*average(values))
    print('Omit one fold',*[average(values[:i]+values[i+1:])[0] for i in range(len(values))])
