"""Reconcile complete master-product evidence against the release crosswalk and phenotype tests."""
from pathlib import Path
import pandas as pd,numpy as np,re
from scipy.stats import fisher_exact
from audit_products import GENERIC,UNKNOWN
o=Path(__file__).parent
def read(n):return pd.read_table(o/n,keep_default_na=False)
g=read('evidence/master_products.tsv.gz')
assert len(g)==137090 and g.gene.is_unique
named=~g['product'].isin(['','-','NA'])&~g['product'].str.contains(UNKNOWN)&~g['product'].str.fullmatch(GENERIC)
ids=set(g.loc[named,'family'])
a=read('../annotations/reconciled_families.tsv.gz').set_index('og')
m=read('../annotations/marker_annotation_evidence.tsv').set_index('family')
v=read('../../sorting_draft/results/neighbour_calls_by_family.tsv.gz').set_index('og')
v=v[v.index.isin(a.index[a.release_unassigned])&(v.f>=1)&(v.share>=.7)]
assert set(g.family)==set(v.index)|set(m.index)
n=g.groupby('family').size()
assert (a.loc[n.index,'members']==n).all()
s=m[m.stable]
c={'markers':m.index,'release':m.index[m.release_unassigned],'stable':s.index,'emptyDomain':s.index[s.lit_class=='iii'],'loose':v.index,'strict':v.index[(v.f>=2)&(v.share>=.9)]}
r=read('results/cohort_product_coverage.tsv').iloc[[0,1,2,5,6,7]]
rows=[]
for (label,k),t in zip(c.items(),r.itertuples()):
 assert len(k)==t.families and len(ids&set(k))==t.families_with_any_named_observed_product
 w=g[g.family.isin(k)]
 assert len(w)==t.observed_genes
 rows.append([label,len(k),len(ids&set(k)),len(set(k)-ids),len(w)])
print(rows)
pd.DataFrame(rows,columns=['group','families','named','unlabelled','genes']).to_csv(o/'verified.tsv',sep='\t',index=False)
f=g[g.family=='48PRr2__single_SemiBin_47_sub::48PRr2_947334_4']
assert len(f)==504 and f['product'].str.contains('zinc|ZIP',case=False).sum()==295
assert f.eggnog_og.eq('arCOG10317').sum()==475
h=read('../../sorting_draft/results/shortlist/fitness_best_hits.tsv.gz')
out=[]
for k in ('loose','strict'):
 for omit in (False,True):
  z=h[h.q.isin(set(c[k])-(ids if omit else set())) & (h.n_specific>0)].copy()
  z['cov']=z['len']/z.slen
  z=z.sort_values(['bits','pid','cov','q'],ascending=[False,False,False,True]).drop_duplicates(['orgId','locusId'])
  ph=z.groups.map(lambda w:set(x.startswith(('carbon source','nitrogen source','nutrient','respiratory growth','anaerobic')) for x in w.split(';')))
  y=ph[ph.map(len)==1].map(lambda x:next(iter(x))).astype(bool)
  pred=z.loc[y.index,'pcat'].isin(list('CEFGHIPQ'))
  t=pd.crosstab(y,pred).reindex(index=[True,False],columns=[True,False],fill_value=0)
  out.append([k,omit,len(y),int((y==pred).sum()),y.mean()*pred.mean()+(1-y.mean())*(1-pred.mean()),fisher_exact(t).pvalue])
print(out)
pd.DataFrame(out,columns=['rule','exclude_named','targets','matches','expected','fisher']).to_csv(o/'fitness.tsv',sep='\t',index=False)
