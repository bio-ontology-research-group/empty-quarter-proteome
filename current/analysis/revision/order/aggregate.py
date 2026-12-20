import pandas as pd,numpy as np
rows=[]
for mode in ['binary','full']:
 d=pd.concat([pd.read_table(f'results/{mode}{i}.tsv.gz') for i in range(5)])
 for k,g in d.groupby('label'):
  s=pd.read_table('results/tuned.tsv.gz' if mode=='binary' else '../fitness/folds.tsv')
  if mode=='binary':
   t=s[s.label==k]
   assert sorted(zip(g.q,g.org,g.y))==sorted(zip(t.q,t.org,t.y))
  else:
   t=s[(s.condition==k)&(s['subset']=='release')]
   assert t.n.sum()==len(g) and t.positive.sum()==sum(g.y)
  assert g.org.nunique()>=3
  cols=['prev','base','habitat']+(['atlas','combined'] if mode=='binary' else [])
  z=g[cols].sub(g.y,axis=0).pow(2).groupby(g.org).mean()
  delta=(z.iloc[:,-2]-z.iloc[:,-1]).values
  lo,hi=np.quantile(np.random.default_rng(108).choice(delta,(10000,len(delta))).mean(1),[.025,.975])
  rows.append(dict(mode=mode,condition=k,n=len(g),organisms=len(z),**z.mean().to_dict(),gain=delta.mean(),low=lo,high=hi))
a=pd.DataFrame(rows)
print(a.to_string(index=False))
a.to_csv('results/tuning_extra.tsv',index=False,sep='\t')
