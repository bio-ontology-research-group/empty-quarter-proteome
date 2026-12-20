import pandas as pd
def predict(d):
 a=[]
 for r in d.itertuples():
  t=d[d.genome!=r.genome]
  b=t.v.mean()>=.5
  c=t[t.other==r.other]
  if c.empty:continue
  p=b if c.v.mean()==.5 else c.v.mean()>.5
  a.append((r.other,r.genome,int(p==r.v),int(b==r.v)))
 return pd.DataFrame(a,columns=['cluster','mag','family','position'])
toy=pd.DataFrame(dict(genome=list('abcd'),other=list('xxyy'),v=[1,1,1,0]))
assert list(predict(toy).family)==[1,1,0,0]
assert len(predict(toy.assign(genome=list('aacd'))))==2
d=pd.read_table('../P123/local.tsv')
for name,z in [('all',d),('clean',d[d.clean])]:
 a=predict(z)
 a.to_csv(name+'.tsv',sep='\t',index=False)
 g=a.groupby('cluster')[['family','position']].mean()
 v=g.family-g.position
 print(name,len(a),len(g),a[['family','position']].sum().tolist(),g.mean().tolist(),v.mean(),(v.sum()-v.max())/(len(v)-1),(v.sum()-v.min())/(len(v)-1))
