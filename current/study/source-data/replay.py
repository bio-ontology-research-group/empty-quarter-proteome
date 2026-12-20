"""Recompute paired read shares, conditional estimates and the Negev sensitivity analysis."""
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import product
P=Path(__file__).resolve().parent
def read(f,**kw):return pd.read_table(P/f,**kw)
def save(t,name): t.to_csv(P/name,sep='\t',index=False)
d=read('carrier-input.tsv.gz')
s=read('species.tsv.gz',index_col=0)
m=read('membership.tsv.gz',index_col=0)
rank=read('priority.tsv')
assert set(rank.cooc_group)==set(m.columns) and rank.family.nunique()==len(m.columns)
v=s.query('RD_all_n >= 10').dropna(subset=['RD_all']).copy()
v['size']=np.log10(100*v.size_bp/v.completeness)
def fit(v,x):
 t=pd.concat([v[['RD_all','completeness','contamination','size_bp']].assign(size=v['size']).drop(columns='size_bp'),x],axis=1)
 z=t-t.groupby(v.stratum).transform('mean')
 X=z.iloc[:,1:].values
 b,_,rk,_=np.linalg.lstsq(X,z.RD_all,rcond=None)
 assert rk==X.shape[1]
 err=z.RD_all-X@b
 var=err.dot(err)/(len(z)-v.stratum.nunique()-rk)
 return b[3:],(b/np.sqrt(np.diag(np.linalg.inv(X.T@X))*var))[3:]
g=['L','other','Donly','Conly']
assert (s[g].sum(axis=1)<=1).all()
assert np.all(s.L+s.other+s.Donly==m.M90.reindex(s.index,fill_value=0))
assert np.all(s.L+s.other+s.Conly==m.M11.reindex(s.index,fill_value=0))
print('Joint fit',len(v),v[g].sum().to_list(),fit(v,v[g]))
for k in ['M90','M11','M108']:
 x=m[[k]].reindex(v.index,fill_value=0)
 beta,t=fit(v,x)
 print(k,beta,t)
 assert abs(t[0]-rank.query('cooc_group==@k and variable=="RD"').screen_t.item())<.005
# Replicates within matched batches, batches within visits, visits within sites
a=d[m.index].div(d.denominator,axis=0)*100
def paired(a):
 q=d.query('batch_status=="complete"')
 z=a.loc[q.index].groupby([q.site,q.trip,q.batch,q.compartment]).mean()
 z=z.xs('Deep',level=3)-z.xs('RootAdjacent',level=3)
 return z.dropna().groupby(level=[0,1]).mean().groupby(level=0).mean()
x=paired(a)
u=s.loc[m.index,g]
q=x@u
q['D']=q.L+q.other+q.Donly
q['C']=q.L+q.other+q.Conly
ref=read('site-differences.tsv').set_index('site')
assert np.allclose(q,ref.loc[q.index,q.columns])
w=x.mean()[u.L==1].sort_values(ascending=False)
print('Ordered group',w.head(3),w.head(3).sum(),(w<0).sum())
save(w.rename_axis('genome').reset_index(name='mean_pp'),'ordered-species.tsv')
print('after omission',q[['L','D','C']].mean()-w.head(3).sum())
print("without flagged, original denominator", (x@u.mul((~s.loc[m.index].flag).astype(int),axis=0)).mean())
print("simpler model sensitivity", [fit(v.drop(index=w.index[:3]),m[[k]].reindex(v.drop(index=w.index[:3]).index,fill_value=0)) for k in ["M90","M11"]])
print('residual group',fit(v[~v.index.isin(w.head(3).index)],v.loc[~v.index.isin(w.head(3).index),g]))
rows=[]
for r in rank.itertuples():
 ids=m.index[(m[r.cooc_group]==1)&~s.loc[m.index].flag]
 t=d.query('extract_dna>0 and sample_id!="F45PRr3"').copy()
 t['share']=t[ids].sum(axis=1)
 t['scaled']=t.share*t.extract_dna
 t['mapped']=t.share/t.denominator
 h=t.groupby(['site','trip','compartment'])[['share','mapped','scaled']].mean()
 left=h.xs('RootAdjacent',level=2)
 right=h.xs('Deep' if r.variable=='RD' else 'Surface',level=2)
 rat=np.log2(left.where(left>0)/right.where(right>0)).dropna()
 z=rat.groupby(level=0).mean()
 rows.append([r.cooc_group,r.variable,len(rat),len(z),*z.median()])
save(pd.DataFrame(rows,columns=['id','contrast','visits','sites','share','mapped','scaled']),'dna-summary.tsv')
# Selection of first mates in Supplementary Data 5. All genes retain the original row numbers.
y=read('rna-subset.tsv.gz',index_col=0)
lib=read('library.tsv')
pair=read('matches.tsv',header=None).values
gen=y.loc[pair[:,0]].genome
counts=y.loc[pair.ravel(),lib.run_accession].values.reshape(len(pair),6,-1)
tot=counts[:,0].sum(axis=1)
big=gen.groupby(gen).size()
ab=pd.Series(tot,index=gen.values).groupby(level=0).sum().sort_values(ascending=False)
print('RNA',sum(tot),sum(tot==0),sum(sorted(tot)[-12:]),ab.head(3))
X=np.stack([counts[:,0],counts[:,1:].mean(1)],axis=1)
Y=np.stack([X[gen.values==k].sum(0) for k in ab.index])
def mh(a,b):
 z=np.concatenate((a,b),axis=1)
 den=np.maximum(z.sum(1),1)
 return (z[:,0]*z[:,3]/den).sum()/(z[:,1]*z[:,2]/den).sum()
for time in (0,55):
 def phase(t):return Y[:,:,lib.time==t]
 ref=sum(phase(t).sum(2) for t in (3,6,12))
 hit=phase(time).sum(2)
 print(time,'all, omit 1 and 3', [mh(hit[k:],ref[k:]) for k in [0,1,3]])
 # Delete one of the three libraries independently at each of the four times.
 from collections import Counter
 sel=list(product(range(3),repeat=4))
 res=[]
 for idx in sel:
  samp=[np.delete(phase(t),j,axis=2).sum(2) for t,j in zip([time,3,6,12],idx)]
  res.append(mh(samp[0],sum(samp[1:])))
 print('library omissions',len(res),min(res),max(res))
from scipy.stats import t as student
# Nominal residual t ratios from the four-group model.
beta,tstat=fit(v,v[g])
df=len(v)-v.stratum.nunique()-7
print('Nominal tests',df,student.sf(abs(tstat),df)*2)
clean=u.mul((~s.loc[m.index].flag).astype(int),axis=0)
q2=x@clean
q2['D']=q2.L+q2.other+q2.Donly
q2['C']=q2.L+q2.other+q2.Conly
ix=np.random.default_rng(20261216).integers(len(x),size=(10000,len(x)))
lo,hi=np.percentile(q2.values[ix].mean(1),[2.5,97.5],axis=0)
N=clean.sum()
N['D']=N.L+N.other+N.Donly
N['C']=N.L+N.other+N.Conly
filtered=pd.DataFrame(dict(group=q2.columns,n=N.values,mean=q2.mean().values,low=lo,high=hi))
save(filtered,'filtered.tsv')
print(filtered)
print('exclusion flags among largest',s.loc[w.index[:3],'flag'].to_list())
print('top 12 and 13',sorted(tot)[-13:-11])
keep=np.ones(len(tot),bool)
keep[np.argsort(tot)[-12:]]=False
Y=np.stack([X[(gen.values==k)&keep].sum(0) for k in ab.index])
for time in (0,55):
 print('omit 12',time,mh(phase(time).sum(2),sum(phase(t).sum(2) for t in (3,6,12))))
