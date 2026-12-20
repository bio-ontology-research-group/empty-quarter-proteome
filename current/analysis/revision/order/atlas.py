import pandas as pd,numpy as np,duckdb as db,sys,hashlib
sys.path.insert(0,'../fitness')
from refit import logit
db.execute('set threads=6')
m=pd.read_table('../../sorting_draft/results/gspa/gspa_mapping_families_ge20sp.tsv.gz',usecols=['family','any_primary_fam','any_primary_ident','any_primary_qcov','any_primary_tcov']).rename(columns={'family':'q','any_primary_fam':'fam_id'})
assert m.q.is_unique and len(m)==125798
terms=db.sql("""select distinct q,fam_id,version,ontology,term,tier,best_channel from m join
 (select fam_id,'v1' version,ontology,term,tier,best_channel from 'raw/atlas_parquet/*.parquet'
 where ontology in ('GO_MF','GO_BP','KO','EC3','EC4','KEGG_PATHWAY','KEGG_MODULE','CURATED_SYSTEM','NONENZ_SYSTEM') and regexp_matches(tier,'^Tier[1234]')
 union all select fam_id,'v5',ontology,term,tier,'overlay' from 'raw/ml_v5_annotations_calls.parquet') using(fam_id)""").df()
print(terms.groupby(['version',terms.tier.str[:5]]).q.nunique())
p=pd.read_table('../rank/ranked.tsv').drop_duplicates('family').rename(columns={'family':'q'})
j=p[['q','priority','release_unassigned']].merge(m,validate='1:1').merge(terms,how='left')
j.to_csv('results/priorities.tsv',index=False,sep='\t')
print(j[j.priority & j.release_unassigned].to_string(index=False)[:900])
print(j[j.priority & j.tier.str.startswith(('Tier1','Tier2'),na=False)].groupby(['version','release_unassigned']).q.nunique())
a=pd.read_table('../annotations/fitness_annotation_map.tsv.gz')
d=pd.read_table('../fitness/analysis_rows.tsv.gz').drop(columns=['pcat','f','share','pfam']).merge(a[['q','pcat','f','share','pfam','release_unassigned']],on='q',validate='m:1')
d=d[d.release_unassigned & d.f.notna() & d.pcat.notna()]
counts=pd.read_table('results/counts.tsv.gz').set_index('family').carriers
d=d.merge(m,on='q',validate='m:1');d['carriers']=d.q.map(counts)
print('eligible',d.q.nunique(),d.carriers.isna().sum())
assert d.carriers.notna().all()
terms=terms[terms.q.isin(d.q)]
terms.to_csv('results/fitness_terms.tsv.gz',sep='\t',index=False)
rows=[];rng=np.random.default_rng(20261218)
for label,g in d.groupby('condition_class'):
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
  te=z.orgId.eq(org).to_numpy()
  tr=~(z.blocked_group.isin(z.blocked_group[te])|z.fam_id.isin(z.fam_id[te].dropna())).to_numpy()
  assert not (tr&te).any()
  if tr.sum()<30 or len(np.unique(y[tr]))<2:continue
  keep=A[tr].sum(0)>=10
  aug=np.column_stack([base,depth,A[:,keep]])
  X=[base,np.c_[base,hab.fillna(0)],aug,np.c_[aug,hab.fillna(0)]]
  preds=np.column_stack([np.full(te.sum(),y[tr].mean())]+[logit(x[tr],y[tr],x[te]) for x in X])
  for sub,test in [('all',np.ones(te.sum(),bool)),('covered',z.annotated.values[te])]:
   if test.sum():
    brier=((preds[test]-y[te][test,None])**2).mean(axis=0)
    rows.append([label,org,sub,test.sum(),y[te][test].sum(),z.annotated.values[te][test].sum(),z.overlay.values[te][test].sum(),keep.sum(),*brier])
out=pd.DataFrame(rows,columns='condition org subset n events calls v5 terms prev base habitat atlas combined'.split())
out.to_csv('results/folds.tsv',index=False,sep='\t')
summary=[]
for (label,subset),g in out.groupby(['condition','subset']):
 gain=(g.atlas-g.combined).values
 lo,hi=np.quantile(rng.choice(gain,size=(10000,len(g))).mean(1),[.025,.975])
 summary.append([label,subset,len(g),*g[['n','events','calls','v5']].sum(),*g[['prev','base','habitat','atlas','combined']].mean(),gain.mean(),lo,hi])
s=pd.DataFrame(summary,columns='condition subset organisms n events calls v5 prev base habitat atlas combined gain low high'.split())
print(s.to_string(index=False))
s.to_csv('results/fitness.tsv',index=False,sep='\t')
