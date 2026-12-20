import pandas as pd,numpy as np,sys,gzip
sys.path.insert(0,'../batch')
import refit
v,a,n,e=refit.load()
bad=set(open('../flags/mag_exclusion_union.txt').read().split())
p=pd.read_table('../rank/ranked.tsv')
p=p[p.priority & p.variable.ne('km')]
m={}
for line in gzip.open('../../sorting_draft/inputs/og_by_species.tsv.gz','rt'):
 f,_,z=line.rstrip().split('\t')
 if f in set(p.family):m[f]=set(z.split(','))-e
rows=[]
for mode in ('all','clean'):
 for r in p.itertuples():
  d=v[v.extract_dna.gt(0)].copy()
  if mode=='clean':d=d[d.sample_id.ne('F45PRr3')]
  d['total']=a[d.index][:,np.isin(n,list(m[r.family]-(bad if mode=='clean' else set())))].sum(1)
  d['scaled']=d.total*d.extract_dna
  other='Surface' if r.variable=='RS' else 'Deep'
  g=d.groupby(['site','trip','compartment'])[['total','scaled']].mean().unstack()
  z=g.xs('RootAdjacent',level=1,axis=1);w=g.xs(other,level=1,axis=1)
  b=np.log2(z.where(z>0)/w.where(w>0)).dropna()
  t=b.groupby('site').mean()
  rows.append([mode,r.family,r.variable,r.direction,len(b),len(t),*t.median()])
q=pd.DataFrame(rows,columns='mode family variable direction visits sites logratio scaled'.split())
q.to_csv('results/dna.tsv',sep='\t',index=False)
print(q.groupby(['mode','direction','variable']).agg({'visits':['min','max'],'sites':['min','max'],'logratio':lambda x:sum(x<0),'scaled':lambda x:sum(x<0)}).to_string())
print(q[q['mode']=='clean'][['direction','variable','sites','logratio','scaled']])
