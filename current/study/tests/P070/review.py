"""Recount independently using og_by_species. Run from study."""
from pathlib import Path
import pandas as pd
import gzip
r=Path('../analysis')
inp=r/'sorting_draft/inputs'
def read(p):return pd.read_csv(p,sep='\t',keep_default_na=False)
calls=read(r/'revision/biology/evidence/marker_calls.tsv.gz')
m=calls.query('analysis=="original" and direction=="+" and variable in ["RS","RD"]')[['family','cog','ko','class_release','catalogue_species']].drop_duplicates()
assert m.family.is_unique
m=m.set_index('family')
occ=[]
with gzip.open(inp/'og_by_species.tsv.gz','rt') as f:
 ids=set(m.index)
 for l in f:
  k,_,s=l.rstrip('\n').split('\t')
  if k in ids:occ.extend((k,g) for g in s.split(','))
df=pd.DataFrame(occ,columns=['family','genome']).drop_duplicates()
assert (df.groupby('family').size().reindex(m.index)==m.catalogue_species).all()
tax=read(inp/'taxonomy_r232.tsv')
tax['order']=tax.canonical_gtdb_r232_classification.str.extract(';(o__[^;]+);')
df=df.merge(tax,on='genome',how='left',validate='m:1').join(m,on='family')
assert df.checkm_completeness.notna().all()
print('pandas',pd.__version__)
for label,d in [('all',df),('strict',df.query('checkm_completeness>=90 and contamination<5'))]:
 n=d.query('cog=="N"')
 b=n.query('ko=="ko:K02392" and catalogue_species==38')
 d=d.assign(small=d.genome.isin(b.genome),shared=d.genome.isin(n.genome)&d.order.notna())
 out=read(Path('tests/P070')/(label+'.tsv')).set_index('family')
 assert set(out.index)==set(m.query('cog!="N"').index)
 for col,val in [('size',d.groupby('family').size()),('shared',d.groupby('family').shared.sum()),('orders',d[d.shared].groupby('family').order.nunique()),('smallFlgG',d.groupby('family').small.sum())]:
  assert (out[col]==val.reindex(out.index,fill_value=0)).all()
 assert (out['class']==m.loc[out.index,'class_release']).all()
 assert ((out.fraction-(out.smallFlgG/out['size']).fillna(-1)).abs()<1e-12).all()
 print(label,n.genome.nunique(),len(b),out.query('shared>=30 and orders>=10')['class'].value_counts())
 print(out.sort_values('fraction',ascending=False).join(m).groupby('class').head(2).to_string())
 print('order sets among shared carriers for each N marker')
 print(d[d['class_release'].eq('unassigned')].merge(n[['genome','family']],on='genome').groupby(['family_x','family_y']).order.nunique().groupby(level=1).max().to_string())
