import pandas as pd,platform
from pathlib import Path
from collections import Counter
p=Path('../analysis/revision')
def get(f):return pd.read_csv(p/f,sep='\t',keep_default_na=False)
def positive(x):return x.gt(0).all(axis=1).groupby(level=0).all()
assert positive(pd.DataFrame([[1,2,3],[1,-1,2],[2,2,2]],index=['a','a','b'])).tolist()==[False,True]
print(platform.python_version(),pd.__version__,'pilot passed')
b=get('biology/results/figure3d_source_rows.tsv')
b=b[(b.analysis=='original')&(b.direction=='+')&b.variable.isin(['RS','RD'])&(b.cog.str.len()==1)&(b.cog!='S')]
r=pd.concat([get('batch/results/robust_full_'+v+'.tsv.gz') for v in ['RS','RD']]).rename(columns={'q':'q_full'})
x=b[['family','variable','cog']].merge(r,left_on=['family','variable'],right_on=['family','contrast'],how='left',validate='1:1')
print('missing',x[x.contrast.isna()][['family','variable','cog']]);assert x[x.cog=='N'].contrast.notna().all()
t=['screen_t','tree_t','t']
q=['screen_q','tree_q','q_full']
x[t+q]=x[t+q].apply(pd.to_numeric)
for mask in [x.cog=='N',x.cog!='N']:
 y=x[mask].set_index('family')
 z=positive(y[t])
 print(len(y),len(z),z.sum(),y[t].gt(0).groupby(level=0).all().sum().tolist())
 h=(y[t]>0)&(y[q].set_axis(t,axis=1)<.05)
 print('pass all contrasts per test',h.groupby(level=0).all().sum().tolist(),'any triple',h.all(axis=1).groupby(level=0).any().sum())
 if mask.equals(x.cog=='N'):
  assert len(z)==18
  y[['variable',*t,*q]].to_csv('tests/P068/rows.tsv',sep='\t')
  c=get('biology/evidence/family_carriers.tsv.gz').set_index('family').loc[z.index].iloc[:,0].str.split(',')
  tax=get('biology/evidence/taxonomy.tsv.gz').set_index('genome').iloc[:,0].str.split(';').str[3]
  lead=c.map(lambda a:Counter(tax.loc[a]).most_common(1)[0][0])
  print(c.map(frozenset).nunique(),lead.value_counts(),[z[lead!=o].mean() for o in lead.unique()])
  print('pairwise Jaccard',pd.Series([len(set(a)&set(b))/len(set(a)|set(b)) for i,a in enumerate(c) for b in c.iloc[:i]]).describe())
print('missing counts',x[t].isna().sum(), 'minimum observed',x[t].min())
assert x[t].min().min()>0
print(x[x.cog=='N'].tree_q.min())
for test in ('screen','tree'):
 raw=get('batch/results/'+test+'.tsv.gz').set_index('og' if test=='screen' else 'Unnamed: 0')
 for v in ('RD','RS'):
  part=x[x.variable==v].set_index('family')
  for col in ['t','q']:
   a=pd.to_numeric(raw[col+'_'+v].reindex(part.index))
   b=part[test+'_'+col]
   print(test,v,col,'additional',a[b.isna()].dropna().to_dict(),'max abs error',(a-b).abs().max())
a=get('biology/results/table2_function_source_rows.tsv.gz')
a=a[(a.habitat=='root-adjacent')&a.function.str.startswith('RND')]
b=get('biology/evidence/marker_calls.tsv.gz')
b=b[b.family.isin(a.family)&b.variable.isin(['RD','RS'])&(b.direction=='+')]
old,new=[set(zip(g.family,g.variable)) for _,g in b.groupby('analysis')]
families=lambda pairs:{i for i,j in pairs}
print(len(families(old)),len(families(new)),len(families(old)&families(new)),len(families(old&new)))
assert len(families(old&new))==6
