# From project root: python3 tests/P032/independent/check.py
from collections import Counter
import csv,gzip,sys
from fractions import Fraction
from math import comb
from statistics import mean
from pathlib import Path
src=Path('../analysis/sorting_draft')
B='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
D='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
def extract(window):
    orient=window[0][0]
    follow=1 if orient=='+' else -1
    assert orient in ('+','-')
    t=window.get(follow,())
    return (len(window)==9,t[:3]==(orient,'COG2059','Chromate_transp'),any(x[-1]==D for i,x in window.items() if i!=follow), t[-1:]==(D,))
toy={0:('-','-','-',B),-1:('-','COG2059','Chromate_transp','-'),1:('+','-','-',D)}
assert extract(toy)==(False,True,True,False)
toy[-1],toy[1]=toy[1],toy[-1]
assert extract(toy)==(False,False,False,True)
print(sys.version,'toy OK')
with open(src/'inputs/taxonomy_r232.tsv') as inp:
    tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[4] for r in csv.DictReader(inp,delimiter='\t')}
w={}
with gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as inp:
    for row in csv.reader(inp,delimiter='\t'):
        if row[0]!=B: continue
        i=int(row[5])-int(row[3])
        assert i==int(row[4])
        if abs(i)>4: continue
        k=tuple(row[1:4])
        assert i not in w.setdefault(k,{})
        w[k][i]=row[8],row[13],row[16],row[10]
        if i==0: assert row[10]==B
copies=Counter(k[0] for k in w)
rows=[(g,tax[g],*extract(window)) for (g,*_),window in w.items()]
print(len(rows),len(copies),sum(r[3] for r in rows),len({r[0] for r in rows if any(r[4:])}),sum(r[-1] for r in rows))
print('All loci (transporter,DUF outside +1)',Counter(r[3:5] for r in rows))
rows=[r for r in rows if copies[r[0]]==1]
print('single',len(rows))
rows=[r for r in rows if r[2]]
print('full single',len(rows))
rows=[r for r in rows if r[1].removeprefix('f__')]
print('known',len(rows),Counter(r[3:] for r in rows))
dist={0:1}
diff=[]
pos=obs=0
for f in sorted(set(r[1] for r in rows)):
    z=[r for r in rows if r[1]==f]
    n,a,b,c=len(z),sum(r[3] for r in z),sum(r[4] for r in z),sum(r[3] and r[4] for r in z)
    if 0<a<n and 0<b<n:
        pos+=b
        obs+=c
        diff.append(Fraction(c,a)-Fraction(b-c,n-a))
        print(f,n,a,b,c,diff[-1])
        new=Counter()
        for i in range(max(0,a+b-n),min(a,b)+1):
            for j,count in dist.items():
                new[i+j]+=count*comb(a,i)*comb(n-a,b-i)
        dist=new
print(len(diff),pos,obs,'min tail',Fraction(dist[max(dist)],sum(dist.values())))
if len(diff)>1: print('mean diff',mean(diff),'leave one',[(sum(diff)-d)/(len(diff)-1) for d in diff])
if len(diff)>=3 and pos>=10 and dist[max(dist)]*20<=sum(dist.values()):
    print('tail',Fraction(sum(v for i,v in dist.items() if i>=obs),sum(dist.values())))
