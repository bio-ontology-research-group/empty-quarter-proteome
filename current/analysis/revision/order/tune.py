"""Outer organism holdout, nested organism validation with matching leakage blocks."""
import hashlib,sys,gzip
mode=sys.argv[1] if len(sys.argv)>1 else 'standard'
assert mode in ('standard','binary','full')
part=int(sys.argv[2]) if len(sys.argv)>2 else None
import numpy as np,pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
def train(z,base,A,depth,hab,y,outer,tr,te):
 def exclude(i,j):
  return i[~(z.blocked_group.iloc[i].isin(z.blocked_group.iloc[j])|z.fam_id.iloc[i].isin(z.fam_id.iloc[j].dropna())).values]
 grid=np.array([.0001,.001,.01,.1,1.,10.])
 def fit(i,j,choice=None):
  cols=A[i].sum(0)>=10
  aug=np.c_[base,depth,A[:,cols]]
  results=[]
  designs=[base,np.c_[base,hab.fillna(0)],aug,np.c_[aug,hab.fillna(0)]]
  for k,x in enumerate(designs[:2] if mode=='full' else designs):
   sd=x[i].std(0);mu=x[i].mean(0);sd[sd<1e-8]=1.
   if mode!='standard':sd[((x[i]==0)|(x[i]==1)).all(axis=0)]=1
   xx=(x[i]-mu)/sd;xt=(x[j]-mu)/sd
   model=LogisticRegression(warm_start=True,max_iter=500,tol=1e-7)
   pred=[]
   for C in (grid if choice is None else [choice[k]]):
    model.set_params(C=C).fit(xx,y[i])
    assert model.n_iter_[0]<500
    pred.append(model.predict_proba(xt)[:,1])
   results.append(pred)
  return np.array(results)
 loss=[]
 for i,j in GroupKFold(4).split(tr,groups=z.orgId.values[tr]):
  t=tr[j];r=exclude(tr[i],t)
  if len(set(y[r]))<2:continue
  err=(fit(r,t)-y[t])**2
  loss.extend(err[:,:,z.orgId.values[t]==org].mean(2) for org in set(z.orgId.values[t]))
 assert len(loss)
 choice=grid[np.mean(loss,0).argmin(axis=1)]
 pred=fit(tr,te,choice)[:,0,:]
 return choice,pred
m=pd.read_table('../../sorting_draft/results/gspa/gspa_mapping_families_ge20sp.tsv.gz',usecols=['family','any_primary_fam','any_primary_ident','any_primary_qcov','any_primary_tcov']).rename(columns={'family':'q','any_primary_fam':'fam_id'})
assert m.q.is_unique and len(m)==125798
a=pd.read_table('../annotations/fitness_annotation_map.tsv.gz')
d=pd.read_table('../fitness/analysis_rows.tsv.gz').drop(columns=['pcat','f','share','pfam']).merge(a[['q','pcat','f','share','pfam','release_unassigned']],on='q',validate='m:1')
d=d[d.release_unassigned & d.f.notna() & d.pcat.notna()]
counts=pd.read_table('results/counts.tsv.gz').set_index('family').carriers
if mode=='full':
 d['carriers']=d.q.map(pd.read_table('results/all_counts.tsv').set_index('q').n)
 d['fam_id']=np.nan
else:
 d=d.merge(m,on='q',validate='m:1');d['carriers']=d.q.map(counts)
print('eligible',d.q.nunique(),d.carriers.isna().sum())
assert d.carriers.notna().all()
terms=pd.read_table('results/fitness_terms.tsv.gz')
rows=[];rng=np.random.default_rng(20261218)
for label,g in d.groupby('condition_class'):
 if label=='iron_limitation':continue
 z=g.sort_values(['bits','q'],ascending=[False,True]).drop_duplicates('homology_group').reset_index(drop=True)
 print("gate",label,z.blocked_group.nunique(),z.orgId.nunique(),z.defect.nunique())
 if z.blocked_group.nunique()<30 or z.orgId.nunique()<3 or z.defect.nunique()<2:continue
 domain=np.zeros((len(z),64))
 for i,s in enumerate(z.pfam.fillna('')):
  for token in s.split(','):
   if token and token!='-':domain[i,int(hashlib.sha256(token.encode()).hexdigest()[:8],16)%64]=1
 hab=z[['RS','RD','DS','km']]
 base=np.column_stack([z[['pid','qlen','f','share']].fillna(0),pd.get_dummies(z.pcat.fillna('missing'),dtype=float),domain,np.log1p(z.carriers),hab.notna().astype(float)])
 y=z.defect.astype(float).to_numpy()
 s=terms[terms.q.isin(z.q)]
 z['annotated']=z.q.isin(s.q);z['overlay']=z.q.isin(s[s.version.eq('v5')].q)
 A=pd.crosstab(s.q,s.ontology+'_'+s.term).clip(upper=1).reindex(z.q,fill_value=0).to_numpy()
 depth=np.column_stack([z.fam_id.notna(),z.annotated,z.overlay,np.log1p(A.sum(axis=1))])
 for org in sorted(z.orgId.unique()):
  if part is not None and sorted(z.orgId.unique()).index(org)%5!=part:continue
  te=z.orgId.eq(org).to_numpy()
  tr=~(z.blocked_group.isin(z.blocked_group[te])|z.fam_id.isin(z.fam_id[te].dropna())).to_numpy()
  assert not (tr&te).any()
  if tr.sum()<30 or len(np.unique(y[tr]))<2:continue

  choice,pred=train(z,base,A,depth,hab,y,org,np.where(tr)[0],np.where(te)[0])
  for j,i in enumerate(np.where(te)[0]):
   if mode=='full':rows.append([label,org,z.q.iloc[i],y[i],*choice,y[tr].mean(),*pred[:,j]])
   else:rows.append([label,org,z.q.iloc[i],z.annotated.iloc[i],y[i],*choice,y[tr].mean(),*pred[:,j]])
 print('completed',label,flush=True)
if mode!='standard':
 cols='label org q y cb ch prev base habitat' if mode=='full' else 'label org q covered y cb ch ca cc prev base habitat atlas combined'
 pd.DataFrame(rows,columns=cols.split()).to_csv(f'results/{mode}{part}.tsv.gz',index=False,sep='\t')
 sys.exit()
d=pd.DataFrame(rows,columns='label org q covered y cb ch ca cc prev base habitat atlas combined'.split())
d.to_csv('results/tuned.tsv.gz',sep='\t',index=False)
out=[]
for k,g in d.groupby('label'):
 for sub,t in [('all',g),('covered',g[g.covered])]:
  err=t[['prev','base','habitat','atlas','combined']].sub(t.y,axis=0).pow(2).groupby(t.org).mean()
  gain=(err.atlas-err.combined).values
  boot=rng.choice(gain,size=(10000,len(gain))).mean(1)
  out.append([k,sub,len(t),len(err),*err.mean(),gain.mean(),*np.quantile(boot,[.025,.975]),*[roc_auc_score(t.y,t[c]) for c in err]])
s=pd.DataFrame(out,columns='label subset targets org prev base habitat atlas combined gain low high aucP aucB aucH aucA aucC'.split())
s.to_csv('results/tuning.tsv',sep='\t',index=False)
print(s.to_string(index=False))
