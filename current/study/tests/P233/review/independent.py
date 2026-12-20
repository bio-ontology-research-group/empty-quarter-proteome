from collections import defaultdict, Counter
from fractions import Fraction
from statistics import mean
from itertools import combinations
from functools import cache
import csv
def rows(p): return csv.DictReader(open(p),delimiter='\t')
def match(s):
    if None in s:return None
    t=sorted(range(6),key=s.__getitem__,reverse=True)
    return t[0]+t[1]==5 and 0<t[0]<5 and s[t[1]]>s[t[2]]
assert match([1,4,2,2,5,3]) and not match([1]*6)
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in rows('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
ids=defaultdict(list)
for l in open('../../P046/ids'):
    b,g=l.split()
    ids[b].append(g)
a={}
for l in open('../../P046/all.aln'):
    if l.startswith('>'):
        g=l.split()[0][1:]
        a[g]=''
    else:a[g]+=l.strip().upper()
pos={k:{i:c for i,c in enumerate(v) if c!='-'} for k,v in a.items()}
@cache
def score(g,h):
    x,y=pos[g],pos[h]
    ix=x.keys()&y.keys()
    if 10*len(ix)<7*max(len(x),len(y)):return None
    v=Fraction(sum(x[i]==y[i] for i in ix),len(ix))
    return v if 20*v<19 else None
p=[[],[]]
calls={}
for r in rows('../../P231/bins.tsv'):
    b=r['bin']
    if r['flag']!='False' or r['complete']!='True' or len(ids[b])!=2 or r['split']=='-1':continue
    if tax[b][0]!='d__Bacteria' or any(e[3:] in ('','NA') for e in tax[b][3:5]):continue
    assert len(set(ids[b]))==2 and tax[b][3][3:]==r['order']
    if score(*ids[b]) is not None:
        p[int(r['split'])].append(b)
        calls[b]=r['calls']
for u in p:print(len(u),len(set(tax[b][3] for b in u)))
c=Counter(tuple(tax[b][3:5]) for b in p[1])
print('gate',len(set(o for (o,f),v in c.items() if v>=2)))
results=defaultdict(list)
with open('independent.tsv','w') as f:
 for q in p[1]:
    hits=set()
    avail=set()
    for b in p[0]:
        assert tax[b][3]!=tax[q][3]
        outcome=match([score(i,j) for i,j in combinations(ids[q]+ids[b],2)])
        if outcome is not None:avail.add(tax[b][3])
        if outcome:hits.add(tax[b][3])
    print(q,len(avail),len(hits),file=f,sep='\t')
    results[tax[q][3]].append((len(hits)>=2,len(avail)>=2,calls[q] in ('VV','II')))
def report(u):return len(u),sum(t for t,x,y in u),sum(x for t,x,y in u),sum(y for t,x,y in u),sum(t*y for t,x,y in u)
for o,t in sorted(results.items()):print(o,report(t))
print('all',report(sum(results.values(),[])))
r=[mean(x[0] for x in t) for t in results.values()]
print(mean(r),min((sum(r)-v)/(len(r)-1) for v in r),max((sum(r)-v)/(len(r)-1) for v in r))
