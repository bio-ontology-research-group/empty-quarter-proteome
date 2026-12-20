"""Recount all fixed-rule predictions with category-by-category vote matrices."""
from pathlib import Path
import pandas as pd,numpy as np,sys
o=Path(__file__).parent.resolve()
sys.path.insert(0,str(o.parent/'annotations'))
from calibrate import eligible,calls,test_families,group_by_neighbour
from reconcile import annotation,MISSING_COG
def read(p,**kw):return pd.read_table(p,**kw)
a=read(o.parent/'annotations/reconciled_families.tsv.gz',index_col='og',keep_default_na=False)
a['single']=a.cog.str.len()==1
a['legacy_unassigned']=~a.sequence_dark&a.cog.isin(MISSING_COG)
base=o.parents[1]/'sorting_draft/inputs'
C=annotation(base/'og_annot.tsv.gz').cog
labels=C[~C.isin(MISSING_COG)].str[0]
whole=eligible(read(base/'og_neighbours.tsv.gz'))
f=test_families(calls(whole,a,labels))
g=group_by_neighbour(f,whole)
del f,whole
sizes=g.value_counts()
rng=np.random.default_rng(23)
assignments=rng.integers(0,2,(40,len(sizes)))[20:]
E=eligible(read(o.parent/'inputs/nb.neighbours.tsv.gz'))
E=E[E.partner.isin(labels.index)&E.og.isin(g.index)].copy()
E['w']=E.n_genera_adjacent/E.n_genera
E['cat']=E.partner.map(labels)
reference=read(o/'neighbour_calibration_sensitivity.tsv')
app=read(o.parent/'neighbour_calls_by_family.tsv.gz')
res=[]
for group,edges in E.groupby('group'):
 if group not in ('A','B'):continue
 for j,assignment in enumerate(assignments):
  hidden=set(g.index[g.map(dict(zip(sizes.index,assignment)))==1]) & set(edges.og)
  ev=edges[edges.og.isin(hidden)]
  exposure=ev[ev.partner.isin(hidden)].og.nunique()
  for mask in [True,False]:
   src=ev[~ev.partner.isin(hidden)] if mask else ev
   mat=src.groupby(['og','cat']).w.sum().unstack(fill_value=0)
   peak=mat.max(axis=1)
   for rule,total,share in [('permissive',1,.7),('strict',2,.9)]:
    call=mat[(peak>=total)&(peak/mat.sum(axis=1)>=share)].idxmax(axis=1)
    right=call==labels.loc[call.index]
    row=reference[(reference.split==j)&(reference.lineage.str.endswith(group))&(reference.rule==rule)&(reference.choice=='fixed')&(reference.masked_test_labels==mask)].iloc[0]
    assert len(hidden)==row.test_eligible and exposure==row.test_has_hidden_neighbour
    assert abs(len(call)-row.test_called)==0 and abs(right.sum()-round(row.test_called*row.precision))==0
    for cat,v in right.groupby(call):res.append([j,group,mask,rule,cat,len(v),v.sum()])
r=pd.DataFrame(res,columns='split group masked rule category calls correct'.split())
r.to_csv(o/'independent.tsv',sep='\t',index=False)
for (mask,rule),v in r.groupby(['masked','rule']):
 h=v.groupby('category')[['calls','correct']].sum()
 w=app[app[rule]].pcat.value_counts().reindex(h.index,fill_value=0)
 print(mask,rule,np.average(h.correct/h.calls,weights=w),w.sum())
