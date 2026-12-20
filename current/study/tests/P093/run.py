from controls import *
import pandas as pd,gzip,sys
x=pd.read_csv('../P092/pairs.tsv',sep='\t')
x=x[x.hit==1].copy()
x['id']=x.g+'::'+x.c+'_'+(x.i+x.strand.map({'+':1,'-':-1})).astype(str)
u=pd.read_csv('usp.tsv',sep='\t',header=None).set_index(6)
t=x[x.f].set_index('id')
assert u.index.is_unique and t.index.is_unique
assert len(t)==87 and (u.loc[t.index,7]==t.partner).all() and (u.loc[t.index,5]==t.strand).all()
s=SeqIO.to_dict(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
seq={k:str(v.seq).removesuffix('*') for k,v in s.items()}
if 'pilot' in sys.argv:
 k=sorted(t.index)[0]
 print(k,u.loc[k].tolist(),s[k].description)
 scan('pilot',{k:seq[k]})
 quit()
scan('all',seq)
from collections import defaultdict
hits=defaultdict(list)
for l in open('all.dom'):
 if l.startswith('#'):continue
 a=l.split()
 hits[a[0]].append(tuple(map(int,a[15:19])))
def pair(k):
 h=sorted(hits[k],key=lambda a:a[2])
 return len(h)==2 and all(b-a+1>=112 for a,b,c,d in h) and h[0][3]<h[1][2]
assert not any(pair('rev_'+k) for k in seq)
rows=[]
for k,r in u.iterrows():
 n=len(seq.get(k,''))
 good=k in s and 'partial=00;' in s[k].description and set(seq[k])<=set('ACDEFGHIKLMNPQRSTVWY') and r[4]-r[3]+1 in [3*n,3*n+3]
 rows.append([k,r[0],r[7],k in t.index,k in set(x.id),n,good,len(hits[k]),pair(k),good and pair(k),str(hits[k])])
a=pd.DataFrame(rows,columns='id genome family target adjacent n good count two pass2 spans'.split()).set_index('id')
a['order']=a.genome.map(dict(zip(t.g,t.order)))
a['length']=a.n.between(240,340)
a.to_csv('audit.tsv',sep='\t')
b=a[a.target].copy()
assert len(b)==87 and b.n.gt(0).mean()>=.9
print(len(a),len(s),sum(k.startswith('rev_') and bool(v) for k,v in hits.items()))
print(b.groupby(['good','count','two','length']).size())
print(b.groupby('family').pass2.agg(['sum','size']))
print(b.groupby('family').pass2.mean().mean())
o=b.groupby(['order','genome']).pass2.mean().groupby(level=0).mean()
print(o, o.mean(),(o.sum()-o.max())/(len(o)-1),(o.sum()-o.min())/(len(o)-1))
for match in [False,True]:
 def diff(r):
  z=a[(a.genome==r.genome)&~a.adjacent]
  if match:z=z[(z.n-r.n).abs()<=.1*r.n]
  return r.pass2-z.pass2.mean()
 b['delta']=b.apply(diff,axis=1)
 d=b.groupby(['order','genome']).delta.mean().dropna()
 print(match,b.delta.count(),len(d),d.groupby(level=0).mean().agg(['size','mean']))
print(a[~a.adjacent].groupby(['good','length']).pass2.agg(['sum','size']))
