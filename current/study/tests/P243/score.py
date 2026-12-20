exec(open('predict.py').read().split("m=pd.concat")[0])
d=pd.read_table('pred.tsv')
seq={}
with gzip.open('../P241/members.gz','rt') as f:
 want=set(d.near)
 for h in f:
  s=next(f).strip()
  if h[1:].strip() in want:seq[h[1:].strip()]=s
d['hit']=scan('test',d)
old=pd.read_table('../P241/results.tsv').query('copies>1 and not flag').drop_duplicates('focal').set_index('focal')
assert (old.A==d.set_index('gene').loc[old.index,'hit']).all()
print('prior',len(old),old.A.sum())
print(d.groupby('hit').agg({'gene':'size','bin':'nunique','order':'nunique'}))
d.to_csv('results.tsv',index=False,sep='\t')
assert d.bin.nunique()>=30 and d.order.nunique()>=10 and d.groupby('hit').bin.nunique().min()>=10 and d.groupby('hit').order.nunique().min()>=5
for k in ['identity','composition','taxonomy']:d[k]=d[k]==d.hit
v=d.groupby(['hit','order','bin'])[['identity','composition','taxonomy']].mean().groupby(level=[0,1]).mean()
v.to_csv('orders.tsv',sep='\t')
def calc(w):
 a=w.groupby(level=0).mean().mean()
 a['gain']=a.identity-max(.5,a.composition,a.taxonomy)
 return a
print(v.groupby(level=0).mean(),calc(v))
p=pd.DataFrame([calc(v.drop(o,level=1)) for o in sorted(set(d.order))])
print(p.agg(['min','max']))
