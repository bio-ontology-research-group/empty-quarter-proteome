import pandas as pd,numpy as np,ast
d=pd.read_csv('scores.csv')
t=pd.read_csv('primary.csv')
z=d[d.g.isin(t.g)].copy()
assert z.valid.all() and len(z)==151
z['YciI']=z[['x0','x1','x2']].idxmax(axis=1)
z['sigma']=z[['y0','y1','y2']].idxmax(axis=1)
print(pd.crosstab([z.focal,z.YciI],z.sigma))
print(z[(~z.focal)&(z.YciI=='x1')&(z.sigma=='y1')].g.nunique())
for i,(frame,f) in enumerate([(z,'primary'),(z[~z.focal].sort_values('gene').drop_duplicates(['g','family']),'residual')]):
 a=pd.read_csv(f+'.csv').set_index('g')
 for g,b in frame.groupby('g'):
  if len(b)<2:continue
  mat=np.equal.outer(b.YciI.str[-1].values,b.sigma.str[-1].values)
  assert np.isclose(mat.trace()/len(b)-mat.mean(),a.loc[g,'excess'])
 r=a.groupby('order').mean().mean()
 v=ast.literal_eval([s[8:] for s in open('replay/out') if s.startswith('overall')][i])
 assert np.allclose([r.agreement,r.excess,r.baseline],[v[0],v[2],v[5]])
 print(f,len(a),a.n.sum(),a.varies.sum(),v)
print(d[~d.valid][['nx','ny']])
