"""Reconstruct adjacency from sorted raw coordinates, ignoring original row order."""
import csv, gzip, sys
from collections import defaultdict, Counter

def upstream(rows,i):
    direction=rows[i][5]
    assert direction in '+-'
    j=i+(-1 if direction=='+' else 1)
    if 0<=j<len(rows):
        return rows[j]

toy=[(None,)*5+(s,) for s in '+-+-']
assert upstream(toy,1) is toy[2] and upstream(toy,2) is toy[1]
assert upstream(toy,0) is upstream(toy,3) is None
print(sys.version)
order={}
known=set()
focal={}
with open('../P053/targets') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        g=r['g']
        order[g]=r['order']
        known.add(r['gene_n'])
        if r['f']=='True':
            assert g not in focal
            focal[g]=r['gene_n']
assert len(order)==len(focal)==35
def length(r):
    n=int(r[4])-int(r[3])+1
    assert n%3==0
    return n//3-1
by=defaultdict(list)
sig={}
with gzip.open('../P052/bins.gz','rt') as f:
    for line in f:
        r=line.rstrip('\n').split('\t')
        if r[0] in order:
            by[r[0],r[1]].append(r)
            if r[11]=='COG4941':
                assert r[6] not in sig
                sig[r[6]]=length(r)
print('sigma, known, genomes with extras',len(sig),len(known),len({x.split('::')[0] for x in set(sig)-known}))
recovered=set()
groups=defaultdict(set)
tally=Counter()
for (g,c),rows in sorted(by.items()):
    rows.sort(key=lambda r:(int(r[3]),int(r[4])))
    for i,r in enumerate(rows):
        if r[11]!='COG4941':continue
        p=upstream(rows,i)
        if p:
            assert abs(int(p[2])-int(r[2]))==1
        if p and p[5]==r[5] and p[11]=='COG3795':
            recovered.add(r[6])
            continue
        n=sig[focal[g]]
        if not p:label='missing'
        elif p[5]==r[5] and p[11] in ('','-'):label='unknown'
        elif r[14]!='Sigma70_r2,Sigma70_r4_2':label='domains'
        elif 5*abs(length(r)-n)>n:label='length'
        else:label='eligible'
        print(r[6],length(r),n,p and (p[5]==r[5],p[11]),label)
        tally[label]+=1
        groups[label].add(g)
assert recovered==known
e=groups['eligible']
print(tally,len(e),Counter(order[g] for g in e))
print('pass',len(e)>=15 and len(set(order[g] for g in e))>=3)
