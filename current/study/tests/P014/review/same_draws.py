from pathlib import Path
from collections import defaultdict
import numpy as np, pandas as pd
src=Path('../../../../analysis/revision/discovery')
raw=src/'raw'
t=pd.read_table(raw/'cds.tsv')
ids={(c,l+1,r):i for i,(c,l,r) in enumerate(zip(t.ct,t.start,t.end))}
contigs=defaultdict(list)
strand={}
for path in raw.glob('mags/*.gff'):
 for row in path.open():
  if row.startswith('#'): continue
  c,_,kind,l,r,_,s,_,fields=row.split()
  i=ids[c,int(l),int(r)]
  assert i not in strand and kind=='CDS' and s in ['+','-']
  strand[i]=s
  contigs[c].append((int(l),int(r),i))
assert len(strand)==len(t)
edges=defaultdict(list)
for genes in contigs.values():
 genes.sort()
 for (_,end,i),(start,_,j) in zip(genes,genes[1:]):
  edges[i].append((start-end-1,j,'up' if strand[i]=='-' else 'down'))
  edges[j].append((start-end-1,i,'down' if strand[j]=='-' else 'up'))
adj={b for a in t.index[t.hydro==1] for _,b,_ in edges[a]}
eligible=set(t.query('full==1 & hasX==0 & hydro==0').index)
gen=t.ct.str.partition(':')[0]
distant={g:np.array(sorted(set(rows)&eligible-adj),int) for g,rows in gen.groupby(gen).groups.items()}
match=np.loadtxt(src/'results/matches.tsv',int)
assert (t.hydro.values[match[:,0]]==1).all()
assert (t.full.values[match]==1).all() and not t.hasX.values[match].any()
controls=dict(zip(match[:,0],match[:,1:]))
out=[]
ct,l,r,L,G=[t[k].values for k in ['ct','start','end','length','gc']]
used=set()
for a in sorted(controls):
 options=[e for e in edges[a] if e[1] in eligible and e[1] not in used and strand[a]==strand[e[1]] and 0<=e[0]<=100]
 if not options:continue
 gap,b,side=min(options)
 g=gen[a]
 u=distant[g]
 u=u[(ct[u]!=ct[a]) | (np.maximum(l[u],l[a])-np.minimum(r[u],r[a])>10000)]
 z=np.round((np.log(L[u]/L[b])/.2)**2+((G[u]-G[b])/.04)**2,12)
 ok=np.where(z<=2.25)[0]
 best=min(((z[k],u[k]) for k in ok if u[k] not in used),default=None)
 if best is None:continue
 d=best[1]
 used.update((b,d))
 out.append((a,b,d,g,side,gap))
v=pd.read_table('../triples.tsv')
for x,y in zip(out,v.itertuples(index=False,name=None)):
 assert x[:2]+x[3:]==y[:2]+y[3:]
 if x!=y:
  b=x[1]; u=np.array([x[2],y[2]])
  z=np.round((np.log(L[u]/L[b])/.2)**2+((G[u]-G[b])/.04)**2,12)
  assert abs(z[0]-z[1])<1e-12
  print("tie",b,L[b],G[b],u,L[u],G[u],z)
assert len(out)==len(v)
print(len(out),v.genome.nunique(),'pairs matched')
def terms(x,y):
 total=x.sum(1)+y.sum(1)
 return np.column_stack((x[:,0]*y[:,1],x[:,1]*y[:,0]))/np.maximum(total[:,None],1)
def ratio(w):
 a,b=w.sum(-2).T
 return a/b
assert ratio(terms(np.array([[2,4],[0,0]]),np.array([[3,6],[1,0]])))==1
assert ratio(terms(np.array([[2,1]]),np.array([[1,2]])))==4
lib=pd.read_table(raw/'PRJEB52014.tsv')
assert lib.run_accession.nunique()==len(lib)==24
data={}
for row in lib.itertuples():
 label,h=row.sample_title.split()[-1].split('_')
 y=np.load(raw/'rna'/(row.run_accession+'.npy'))
 assert y.shape==(len(t),) and (y>=0).all()
 data[label,float(h)]=y.astype(float)
assert len(data)==24
def pool(times):
 return sum(data[k,h] for k in 'CEF' for h in times)
Y=np.column_stack([pool([0]),pool([55]),pool([3,6,12])])
def counts(ix):
 return pd.DataFrame(Y[ix]).groupby(v.genome).sum().values
A,B,D=map(counts,[v.A,v.B,v.D])
C=sum(counts([controls[a][j] for a in v.A]) for j in range(5))/5
rng=np.random.default_rng(14014)
for name,x,y in [('A/B',A,B),('B/D',B,D),('A/C',A,C),('B/alternate',B,counts([x[2] for x in out]))]:
 if name=="B/D":drawstate=rng.bit_generator.state
 if name=="B/alternate":rng.bit_generator.state=drawstate
 samples=np.random.default_rng(14014).choice(len(x),(10000,len(x)))
 for i in [0,1]:
  w=terms(x[:,[i,2]],y[:,[i,2]])
  informative=(w.sum(1)>0).sum()
  assert informative>=25
  print(name,[0,55][i],informative,ratio(w),np.quantile(ratio(w[samples]),[.00625,.99375]))
print('median lengths',*[np.median(L[ix]) for ix in [v.A,v.B,v.D]])
