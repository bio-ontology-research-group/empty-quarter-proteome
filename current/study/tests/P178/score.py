import pandas as pd,numpy as np,sys,gzip,re,Bio
from Bio import SeqIO
print(sys.version,pd.__version__,np.__version__,Bio.__version__)
def score(a,b,c):
 def ov(x,y):return int(x[1]-y[0]+1 in (1,4))
 return ov(a,b),ov(b,c)
assert score((1,90),(91,180),(177,266))==(0,1)
assert score((-266,-177),(-180,-91),(-90,-1))==(1,0)
assert score((1,90),(89,178),(179,268))==(0,0)
l=pd.read_csv('../P059/loci',sep='\t')
t=pd.read_csv('../P098/counts.tsv',sep='\t')
t=t[t.target&t.complete&(t.pattern=='FFF')].set_index('id')
raw=SeqIO.to_dict(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
print(len(raw),l.gene.nunique())
out=[]
for _,a in l.groupby(['genome','contig','focal_index']):
 z=a[a.offset==0].iloc[0]
 if z.gene not in t.index:continue
 u=t.loc[z.gene]
 w={}
 for r in a.itertuples():
  s=raw[r.gene];p=s.description.split()
  sign=1 if r.strand=='+' else -1
  assert (int(p[2]),int(p[4]),int(p[6]))==(r.start,r.end,sign)
  if 'partial=00' not in s.description or set(str(s.seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY'):continue
  start=re.search('start_type=([^;]+)',s.description)[1]
  assert start in ('ATG','GTG','TTG') and r.end-r.start+1==3*(len(str(s.seq).rstrip('*'))+1)
  w[r.offset]=(sign,sorted([sign*r.start,sign*r.end]),start)
 k=1 if z.strand=='+' else -1
 def pair(i,d):
  return score(*(w[j][1] for j in [i,i+d,i+2*d]))
 assert all(w[j][0]==k for j in (-2*k,-k,0))
 x,y=pair(-2*k,k)
 bg=[]
 for i,(d,_,_) in w.items():
  js={i,i+d,i+2*d}
  if js.isdisjoint({-2*k,-k,0}) and all(j in w and w[j][0]==d for j in js):
   b,c=pair(i,d);bg.append(c-b)
 out.append([z.gene,z.genome,u.order,u.quality,w[-k][2]==w[0][2]=='ATG',x,y,y-x,len(bg),np.mean(bg) if bg else np.nan])
 if len(out)==1:print('pilot',w[-2*k],w[-k],w[0],x,y)
a=pd.DataFrame(out,columns='id genome order quality atg first second delta n background'.split())
assert len(a)==59 and a.genome.nunique()==59
a.to_csv('results.tsv',sep='\t',index=False)
print(pd.crosstab(a['first'],a.second))
a['excess']=a.delta-a.background
for group in [a,a[a.quality],a[a.atg],a.dropna()]:
 v=group.groupby('order')[['delta','background','excess']].mean()
 print(len(group),len(v),v.mean().to_dict(),sum(v.delta>0))
 if group is a:
  m=v.delta.to_numpy()
  print(v.delta,(m.sum()-m.max())/18,(m.sum()-m.min())/18,np.quantile(np.random.default_rng(178).choice(m,(10000,len(m))).mean(1),[.025,.975]))
