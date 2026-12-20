from pathlib import Path
import gzip
from statistics import mean
from itertools import product
from collections import defaultdict

def window(x):
    contig,index=x.rsplit('_',1)
    return [contig+'_'+str(i) for i in range(int(index)-2,int(index)+3)]
def intact(x,lookup):
    return all(k in lookup for k in window(x))
def match(x,y):
    return int(bool(set(x)&set(y)))
assert match('ab','ab')==match('ab','ba')==match('ab','ac')==1
assert match('ab','cd')==0
assert not intact('x_3',{'x_1','x_2','x_3','x_5'})
base=Path(__file__).resolve().parents[2]
orders=dict(x.split() for x in (base/'P251/verified').read_text().splitlines()[:12])
assert len(orders)==12
groups={}
for line in (base/'P251/bins.tsv').read_text().splitlines():
    b,_,_,o,_,_,strict,old,new=line.split('\t')
    if b in orders:
        assert strict=='1' and orders[b]==o and old and new
        groups[b]=[[],old.split(','),new.split(',')]
for line in (base/'P045/ids').read_text().splitlines():
    b,x=line.split()
    if b in orders: groups[b][0].append(x)
focal=[x for b in orders for group in groups[b] for x in group]
assert len(focal)==len(set(focal))
family={}
for line in (base/'P252/local.tsv').read_text().splitlines():
    f,g=line.split()
    assert g not in family
    family[g]=f
valid={}
with gzip.open(base/'P045/members.gz','rt') as h:
    for header in h:
        x=header.split()[0][1:]
        s=next(h).strip()
        if x in focal:
            assert x not in valid
            valid[x]='partial=00;' in header and bool(s) and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
centres={family[x] for x in focal}
eligible=[]
neighbors={}
for b in orders:
    seen=set()
    bad=[]
    assert all(groups[b])
    for g in sum(groups[b],[]):
        assert g.startswith(b+'::')
        if not valid.get(g): bad.append(('sequence',g))
        w=window(g)
        if seen.intersection(w): bad.append(('overlap',g))
        seen.update(w)
        if not intact(g,family):
            bad.append(('gap',g,set(w)-family.keys()))
            continue
        neighbors[g]={family[w[1]],family[w[3]]}
        if centers_intersect:=centres.intersection(neighbors[g]): bad.append(('focal flank',g))
    print(b,list(map(len,groups[b])),bad)
    if not bad:
        if not eligible:
            for g in sum(groups[b],[]):print(g,sorted(neighbors[g]))
        eligible.append(b)
taxa=sorted({orders[b] for b in eligible})
print(len(eligible),len(taxa))
if len(taxa)<5: raise SystemExit
def calculate(drop=None):
    rows=defaultdict(list)
    for a,b in product(eligible,repeat=2):
        if orders[a]==orders[b] or drop in (orders[a],orders[b]) or a.split('__')[0]==b.split('__')[0]:continue
        for i in range(2):
            v=mean(match(neighbors[x],neighbors[y]) for x,y in product(groups[a][2],groups[b][i]))
            if drop is None and v: print('positive pair',a,b,['M10','old'][i],v)
            rows[orders[a],a,i,orders[b]].append(v)
    for _ in range(2):
        reduced=defaultdict(list)
        for k,r in rows.items():
            key=(k[0],k[2]) if len(k)==3 else k[:-1]
            reduced[key].append(mean(r))
        rows=reduced
    scores={t:[mean(rows[t,i]) for i in range(2)] for t in taxa if t!=drop}
    if drop is None:print(scores)
    rates=list(map(mean,zip(*scores.values())))
    print('omit',drop,rates,rates[0]-rates[1])
calculate()
for t in taxa:calculate(t)
pairs=[(a,b) for a,b in product(eligible,repeat=2) if orders[a]!=orders[b] and a.split('__')[0]!=b.split('__')[0]]
print('bin pairs',len(pairs))
for i in range(2):
    calls=[(x,y) for a,b in pairs for x,y in product(groups[a][2],groups[b][i])]
    print('protein pairs',i,len(calls))
    for x,y in calls:
        for f in neighbors[x]&neighbors[y]:
            print('match',x,y,f,'bin count',sum(any(f in neighbors[z] for z in sum(groups[b],[])) for b in eligible))
