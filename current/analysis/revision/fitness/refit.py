"""Reanalyse existing Fitness Browser observations, leaving each experimental organism out."""
import gzip,hashlib,sys
from pathlib import Path
import pandas as pd,numpy as np
from scipy.optimize import minimize
from scipy.special import expit
here=Path(__file__).resolve().parent
r=here.parents[1]/'sorting_draft'
def read(p):return pd.read_csv(p,sep='\t')
def logit(X,y,T):
 mean=X.mean(0); sd=X.std(0);keep=sd>1e-8
 def design(x):return np.c_[np.ones(len(x)),((x-mean)[:,keep]/sd[keep])]
 a=design(X);b=design(T)
 def loss(w):
  t=a@w
  return np.logaddexp(0,t).sum()-y@t+.5*w[1:]@w[1:],a.T@(expit(t)-y)+np.r_[0,w[1:]]
 fit=minimize(loss,np.zeros(a.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':500,'ftol':1e-11})
 assert fit.success,fit.message
 return expit(b@fit.x)
def estimate(d,subset):
 rows=[]
 for label,g in d.groupby('condition_class'):
  z=g.sort_values(['bits','q'],ascending=[False,True]).drop_duplicates('homology_group').reset_index(drop=True)
  if z.blocked_group.nunique()<30 or z.orgId.nunique()<3 or z.defect.nunique()<2:continue
  domain=np.zeros((len(z),64))
  for i,s in enumerate(z.pfam.fillna('')):
   for token in s.split(','):
    if token and token!='-':domain[i,int(hashlib.sha256(token.encode()).hexdigest()[:8],16)%64]=1
  hab=z[['RS','RD','DS','km']]
  base=np.column_stack([z[['pid','qlen','f','share']].fillna(0),pd.get_dummies(z.pcat.fillna('missing'),dtype=float),domain,np.log1p(z.carriers),hab.notna().astype(float)])
  full=np.column_stack([base,hab.fillna(0)])
  y=z.defect.astype(float).to_numpy()
  for org in sorted(z.orgId.unique()):
   te=z.orgId.eq(org).to_numpy();tr=~z.blocked_group.isin(z.blocked_group[te]).to_numpy()
   assert not (tr&te).any()
   if tr.sum()<30 or len(np.unique(y[tr]))<2:continue
   p0,p1=[logit(x[tr],y[tr],x[te]) for x in (base,full)]
   actual=y[te];k=int(np.ceil(.2*len(actual)))
   def score(p):return np.mean((actual-p)**2)
   def precision(p):return actual[np.argsort(-p,kind='stable')[:k]].mean()
   rows.append([subset,label,org,len(actual),int(actual.sum()),score(y[tr].mean()),score(p0),score(p1),score(p0)-score(p1),precision(p1)-precision(p0)])
 return rows
def main():
 d=read(here/'analysis_rows.tsv.gz')
 f=read(here/'tested_fitness.tsv.gz')
 assert ((f.fit.lt(-1)&f.t.lt(-4))==f.defect).all()
 keys=['orgId','locusId','condition_class']
 check=d.merge(f.groupby(keys).defect.max().rename('recovered'),on=keys,validate='m:1')
 assert len(check)==len(d) and check.defect.eq(check.recovered).all()
 excl=set((r/'inputs/excluded_genomes.txt').read_text().split())
 wanted=set(d.q);counts={}
 with gzip.open(r/'inputs/og_by_species.tsv.gz','rt') as src:
  for line in src:
   q,_,lst=line.rstrip().split('\t')
   if q in wanted:counts[q]=len(set(lst.split(','))-excl)
 d['carriers']=d.q.map(counts)
 print('missing counts',d.carriers.isna().sum(),len(d),flush=True)
 assert d.carriers.notna().all()
 groups={'original':d}
 if len(sys.argv)>1:
  a=read(sys.argv[1]).rename(columns={'release_unassigned':'eligible'})
  g=d.drop(columns=['pcat','f','share','pfam']).merge(a[['q','pcat','f','share','pfam','eligible']],on='q',validate='m:1')
  assert len(g)==len(d)
  g=g[g.eligible & g.f.notna() & g.pcat.notna()]
  groups.update(release=g,no_literature=g[~g.literature_informed])
 rows=[]
 for subset,x in groups.items():
  print(subset,len(x),flush=True);rows.extend(estimate(x,subset))
 out=pd.DataFrame(rows,columns='subset condition organism n positive prevalence baseline habitat gain precision_gain'.split())
 out.to_csv(here/'folds.tsv',sep='\t',index=False)
 rng=np.random.default_rng(20261216);summary=[]
 for (name,label),g in out.groupby(['subset','condition']):
  idx=rng.integers(len(g),size=(10000,len(g)))
  def bounds(col):return np.quantile(g[col].values[idx].mean(1),[.025,.975])
  summary.append([name,label,len(g),g.n.sum(),g.positive.sum(),*g[['prevalence','baseline','habitat','gain']].mean(),*bounds('gain'),g.precision_gain.mean(),*bounds('precision_gain')])
 result=pd.DataFrame(summary,columns='subset condition organisms n positive prevalence baseline habitat gain low high precision_gain plow phigh'.split())
 result.to_csv(here/'summary.tsv',sep='\t',index=False);print(result.to_string(index=False))
if __name__=='__main__':main()
