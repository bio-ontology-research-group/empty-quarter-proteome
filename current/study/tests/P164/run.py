import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
a,b,c=['ko:'+x for x in ('K06718','K00836','K06720')]
def test(w):
 s=w[0][0]
 return all(w.get(j if s=='-' else -j)==(s,k) for j,k in enumerate([c,b,a]))
for s,k in [('+',-1),('-',1)]:
 w={0:(s,c),k:(s,b),2*k:(s,a)}
 assert test(w) and not test(w|{k:(s,a),2*k:(s,b)}) and not test(w|{k:(s,b+',ko:K00777')})
x=pd.read_table('../P040/windows',keep_default_na=False)
rows=[]
for (g,t,i),h in x.groupby(['genome','contig','focal_index']):
 w={r.offset:(r.strand,r.ko) for r in h.itertuples()}
 assert (h['index']==i+h.offset).all()
 if not rows: print(g,t,i,w,test(w))
 rows.append([g,t,i,*w[0],test(w)])
z=pd.DataFrame(rows,columns='mag contig i strand ko hit'.split())
print(len(z),z.mag.nunique())
p=pd.read_table('../P064/results.tsv')
assert len(p)==337
m=p.merge(z,left_on=['genome','contig','idx'],right_on=['mag','contig','i'])
assert len(m)==len(p) and (m.hit==m.exact).all()
T=pd.read_table('../P105/model.tsv',index_col=0)
assert set(T.query('x==1').index)<=set(z.mag)
h=z[z.hit & z.mag.isin(T.index)]
print(h.strand.value_counts(),h.mag.nunique())
h.to_csv('hits.tsv',sep='\t',index=False)
D=T[(T.x==0)|T.index.isin(h.mag)]
assert D.keep.all() and (D.x==0).sum()==3148
v=D.groupby('stratum').x.nunique()
n=D[D.stratum.isin(v[v>1].index)].order.nunique()
print('informative',n,'orders',sum(v>1),'strata')
assert n>=10 and D.x.sum()>=100 and D.groupby('stratum').order.nunique().max()==1
def matrix(d,extra=False):
 y=d[['x','completeness','contamination','size','km_all']]
 if extra:y=pd.concat([y,pd.get_dummies(d[['strategy','trip']].astype(str),dtype=float),np.log(d.n50),d.gc_pct],axis=1)
 return (y-y.groupby(d.stratum).transform('mean')).to_numpy()
def fit(d,extra=False):
 y=matrix(d,extra)
 print(len(d),d.x.sum(),np.linalg.lstsq(np.delete(y,4,1),y[:,4],rcond=None)[0][0])
fit(T);fit(T[T.keep]);fit(D)
y=matrix(D)
blocks=np.array([y[i].T@y[i] for i in D.groupby('order').indices.values()])
def beta(a):return np.linalg.solve(a[:,:4,:4],a[:,:4,4:])[:,0,0]
r=np.random.default_rng(164)
k=len(blocks)
boot=beta(np.einsum('ij,jkl->ikl',r.multinomial(k,np.ones(k)/k,5000),blocks))
omit=beta(blocks.sum(0)-blocks)
print(k,np.percentile(boot,[2.5,97.5]),omit.min(),omit.max())
t=pd.read_table('../../../analysis/sorting_draft/inputs/genome_traits.tsv',index_col=0)
d=D.join(t[['gc_pct','n50','trip','strategy']]).dropna()
print(d.trip.nunique(),d.strategy.nunique())
fit(d,True)
fit(D.query('completeness>=90 and contamination<=5'))
