from controls import *
import sys,gzip,pandas as pd,numpy as np,collections
print(sys.version,pd.__version__,np.__version__)
t=pd.read_csv('targets.tsv',sep='\t').set_index('id')
w=set(pd.read_csv('../P058/window.gz',sep='\t',header=None,usecols=[6])[6])
u=pd.read_csv('usp.tsv',sep='\t',header=None,quoting=3,keep_default_na=False).set_index(6)
s=SeqIO.to_dict(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
seq={k:str(v.seq).removesuffix('*') for k,v in s.items()}
assert u.index.is_unique and set(t.index)<=w and len(set(t.index)&seq.keys())>=.9*len(t)
if 'pilot' in sys.argv:
 k=sorted(t.index)[0]
 print(k,u.loc[k].tolist(),s[k].description)
 scan('pilot',{k:seq[k]})
 quit()
scan('all',seq)
h=collections.defaultdict(list)
for l in open('all.dom'):
 if l.startswith('#'):continue
 a=l.split()
 h[a[0]].append(tuple(map(int,a[17:19])))
def two(k):
 v=sorted(h[k])
 return len(v)==2 and v[0][1]<v[1][0]
assert not any(two('rev_'+k) for k in seq)
abc='ACDEFGHIKLMNPQRSTVWY'
def good(k):
 r=u.loc[k]
 return k in seq and 'partial=00;' in s[k].description and set(seq[k])<=set(abc) and r[4]-r[3]+1-3*len(seq[k]) in [0,3] and r[7] not in ('','-')
def dist(k,j):
 a,b=seq[k],seq[j]
 return sum(abs(a.count(i)/len(a)-b.count(i)/len(b)) for i in abc)+abs(len(a)-len(b))/len(a)
valid=[k for k in u.index if good(k) and two(k)]
print('catalogue retrieved targets good double',len(u),len(seq),len(t),sum(map(good,t.index)),len(set(valid)&set(t.index)))
rows=[]
for k,r in t.iterrows():
 if k not in valid:continue
 js=[j for j in valid if j not in w and u.at[j,0]==r.g and u.at[j,7]!=u.at[k,7] and 10*abs(len(seq[k])-len(seq[j]))<=len(seq[k])]
 if js:
  d,j=min((dist(k,j),j) for j in js)
  rows.append([r.g,r.order,u.at[k,7],k,j,d])
b=pd.DataFrame(rows,columns='genome order family target control distance'.split())
print(len(b),b.order.nunique(),b.family.nunique())
b.to_csv('pairs.tsv',sep='\t',index=False)
assert len(b)>=25 and b.order.nunique()>=8 and b.family.nunique()>=5
