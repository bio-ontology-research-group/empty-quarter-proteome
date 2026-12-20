import pandas as pd
p=pd.read_table('../P015/labels.tsv')
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')
t['order']=t.iloc[:,3].str.extract('o__([^;]+)')
for f in ['hits','unmasked']:
 x=pd.read_table(f+'.tsv',names='q gene id a b n c d m e bits'.split()).merge(p,validate='m:1').merge(t[['genome','order']],how='left',validate='m:1')
 h=x[x.q.str.len()==1]
 y=h[(h.id>=30)&(h.e<=1e-5)&((h.b-h.a+1)>=.7*h.n)&((h.d-h.c+1)>=.7*h.m)]
 y.to_csv(f+'-pass.tsv',sep='\t',index=False)
 print(f)
 for k in 'ABCDE':
  if not (h.q==k).any():print(k,"no hits");continue
  r=h[h.q==k].nlargest(1,'bits').iloc[0]
  s=x[x.q.str.startswith(k)&(x.q!=k)].groupby('q').bits.max()
  print(k,r.family,r.bits,'shuffle',s.max(),(s>=r.bits).sum(),'other',h[(h.q!=k)&(h.family==r.family)].bits.max())
 print(y.groupby(['q','family']).agg({'gene':'size','complete':'sum','genome':'nunique','order':'nunique','bits':'max','label':'sum'}).to_string())
 print(y.groupby('q').order.value_counts())
