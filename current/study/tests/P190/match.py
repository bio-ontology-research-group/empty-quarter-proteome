import pandas as pd,sys
print(sys.version,pd.__version__)
t=pd.read_table('../../../analysis/sorting_draft/inputs/genome_traits.tsv',index_col=0)
u=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0)
t['domain']=u.iloc[:,-1].str.split(';').str[0].str[3:]
t['completeness']=u.checkm_completeness
t['contamination']=u.contamination
s=pd.read_table('../P182/sites.tsv').query('C==1')
g=s.groupby('genome').agg(near=('near','max'),n=('C','size'),o=('order','first')).join(t[['trip','domain','completeness','contamination','gc_pct']])
assert g.trip.notna().all()
print(g.groupby(['domain','near']).size())
g=g[(g.domain=='Bacteria')&(g.o!='o__')]
def pairs(g):
 return g[g.near].reset_index().merge(g[~g.near].reset_index(),on='o')
print('raw',pairs(g).o.nunique())
p=pairs(g.query('completeness>=70 and contamination<=5')).copy()
p['gap']=abs(p.completeness_x-p.completeness_y)
p=p[(p.gap<=10)&(abs(p.gc_pct_x-p.gc_pct_y)<=5)&(p.trip_x==p.trip_y)&(p.n_x==p.n_y)]
keep=[];seen=set()
for r in p.sort_values(['gap','genome_x','genome_y']).itertuples():
 if not seen.intersection([r.genome_x,r.genome_y]):
  seen.update([r.genome_x,r.genome_y]);keep.append(r.Index)
print('possible',len(p),p.o.nunique(),'matched',len(keep),p.loc[keep].o.nunique())
p.loc[keep].to_csv('pairs.tsv',sep='\t',index=False)
