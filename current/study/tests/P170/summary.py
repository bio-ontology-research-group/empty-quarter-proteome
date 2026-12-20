import pandas as pd
d=pd.read_table('sites.tsv')
print(d.domains.value_counts(),d.residues.value_counts(),d.sum(numeric_only=True))
for v in [d,d[d.flagged==0]]:
 for i,x in v.groupby('split'):
  print(i,len(x),x[['mapped','hit','spacing']].sum().tolist())
  for z in [x,x.dropna(subset=['ctrl']),x[x.paired==1].dropna(subset=['ctrl'])]:
   g=z.groupby('order').agg(n=('hit','size'),rate=('hit','mean'),base=('ctrlHit','mean'))
   a=g[g.n>=3]
   print(len(z),z[['hit','ctrlMapped','ctrlHit']].sum().tolist(),len(a),a.rate.mean(),a.rate.min(),a.rate.max(),a.base.mean())
   if z is x: print(a)
