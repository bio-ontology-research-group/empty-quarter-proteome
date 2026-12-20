import gzip,sys,pandas as pd,numpy as np,collections
m='V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2'
a,b,c='ko:K06718','ko:K00836','ko:K06720'
def good(h,i,s):
 d=1 if s=='+' else -1
 return [h.get((i-k*d,s)) for k in (2,1,0)]==[a,b,c]
for s in ('+','-'):
 d=1 if s=='+' else -1
 for z in ([a,b,c],[b,a,c],[a,b+','+a,c]):
  assert good({(4+i*d,s):u for i,u in enumerate(z)},4+2*d,s)==(z==[a,b,c])
h=collections.defaultdict(dict)
f=[]
for l in gzip.open('../../P041/bins.gz','rt'):
 if 'K06720' in l or 'K00836' in l or 'K06718' in l:
  r=l.split('\t')
  g,t,i,s,k=r[0],r[1],int(r[2]),r[5],r[13]
  assert (i,s) not in h[g,t]
  h[g,t][i,s]=k
  if r[7]==m and k==c:f.append((g,t,i,s))
print('first',f[0],h[f[0][:2]])
u=pd.DataFrame([r for r in f if good(h[r[:2]],*r[2:])],columns=['mag','ctg','idx','strand'])
p=pd.read_table('../../P064/results.tsv')
assert (p.exact==p.genome.isin(u.mag)).all()
q=pd.read_table('../../P105/model.tsv',index_col=0)
assert q.loc[q.index.isin(u.mag),'keep'].all()
v=u[u.mag.isin(q.index)]
v.to_csv('linked.tsv',sep='\t',index=False)
d=q[q.index.isin(v.mag)|q.x.eq(0)]
assert d.groupby('stratum').order.nunique().max()==1
j=d[d.groupby('stratum').x.transform('nunique')>1]
print('all',len(f),len(u),u.mag.nunique(),'eligible',len(v),v.mag.nunique(),v.strand.value_counts().to_dict(),len(d),'informative',j.order.nunique(),len(j),j.x.sum())
assert v.mag.nunique()>=100 and j.order.nunique()>=10 and (d.x==0).sum()==3148
def fit(d,extra=False):
 X=d[['x','size','completeness','contamination']]
 if extra:X=X.join(pd.get_dummies(d[['trip','strategy']].astype(str),dtype=float)).join(d.gc_pct).join(np.log(d.n50))
 W=X.join(d.km_all)
 D=(W-W.groupby(d.stratum).transform('mean')).to_numpy()
 print('fit',len(d),d.x.sum(),np.linalg.lstsq(D[:,:-1],D[:,-1],rcond=None)[0][0])
 return D
M=fit(d)
Q=np.array([M[idx].T@M[idx] for idx in d.groupby('order').indices.values()])
def coef(Q):
 return np.linalg.solve(Q[...,:-1,:-1],Q[...,:-1,-1:])[...,0,0]
print('omit',np.percentile(coef(Q.sum(axis=0)-Q),[0,100]))
n=len(Q)
rng=np.random.default_rng(164)
R=rng.multinomial(n,np.full(n,1/n),size=5000)
print('bootstrap',n,np.percentile(coef((R@Q.reshape(n,-1)).reshape(-1,5,5)),[2.5,50,97.5]))
e=d.join(pd.read_table('../../../../analysis/sorting_draft/inputs/genome_traits.tsv',index_col=0)[['trip','strategy','n50','gc_pct']]).dropna()
fit(e,True)
fit(d.query('completeness>=90 and contamination<=5'))
fit(e.query('completeness>=90 and contamination<=5'),True)
print(sys.version,pd.__version__,np.__version__)
Z=pd.get_dummies(d[['x','size','completeness','contamination','stratum']],columns=['stratum'],dtype=float)
print('direct dummy fit',np.linalg.lstsq(Z,d.km_all,rcond=None)[0][0])
