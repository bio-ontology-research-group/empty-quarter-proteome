import pandas as pd, gzip
from collections import Counter
import sys
print(sys.version,pd.__version__)
def count(locs,c,i):
 return len({locs.get((c,k)) for k in range(i-5,i+6)}-{None})
assert count({('a',1):1,('a',11):2,('a',9):2,('b',2):3,('a',12):4},'a',6)==2
p='../analysis/'
m=pd.read_csv(p+'revision/biology/evidence/marker_calls.tsv.gz',sep='\t')
f=m.query('analysis=="original" and cog=="N" and direction=="+" and variable in ["RS","RD"]').drop_duplicates('family').set_index('family')
assert len(f)==18
a,=f.query('ko=="ko:K02392" and catalogue_species==38').index
T=pd.read_csv(p+'sorting_draft/inputs/taxonomy_r232.tsv',sep='\t',index_col=0)
sets={k:{} for k in f.index}
for l in open('tests/P070/hits'):
 k,x=l.split()
 if k not in sets:continue
 g,c=x.split('::')
 c,i=c.rsplit('_',1)
 sets[k].setdefault(g,[]).append((c,int(i)))
for l in gzip.open(p+'revision/biology/evidence/family_carriers.tsv.gz','rt'):
 k,v,*_=l.strip().split('\t')
 if k in sets:assert set(v.split(','))==sets[k].keys()
pos=set(x.strip() for x in gzip.open('tests/P070/positions.gz','rt'))
data=[]
for g,anc in sets[a].items():
 if len(anc)>1:print(g,anc)
 c,i=anc[0]
 d={(u,j):k for k in sets for u,j in sets[k].get(g,[])}
 assert len(d)==sum(len(sets[k].get(g,[])) for k in sets)
 def ok(n):return all(f'{g}::{c}_{k}' in pos for k in range(n-5,n+6))
 q=T.loc[g]
 for c,i in anc:
  data.append(dict(genome=g,order=q.iloc[-1].split(';')[3],strict=q.iloc[0]>=90 and q.iloc[1]<5,complete=ok(i),near=count(d,c,i)-len(set([a])&{k for (u,j),k in d.items() if u==c and abs(j-i)<=5}),shift=count(d,c,i+20) if ok(i+20) else -1,far=len({k for (u,j),k in d.items() if u==c and abs(j-i)>5}),total=len(set(d.values()))))
x=pd.DataFrame(data)
print(x[x.genome.duplicated(False)].to_string())
x=x.groupby("genome",as_index=False).max()
for y in [x,x[x.strict],x[x.complete],x[x['shift']>=0],*(x[x.order!=o] for o in x.order.unique())]:
 print(len(y),y.complete.sum(),Counter(y.near),Counter(y['shift']),sum(y.far>0))
assert (x.near>=8).sum()<19
for g in x.genome:
 d={(u,j):k for k in sets for u,j in sets[k].get(g,[])}
 x.loc[x.genome==g,'peak']=max(count(d,u,j+5) for u,j in d)
print(Counter(x.peak))
x.to_csv('tests/P071/independent/check.tsv',sep='\t',index=False)
