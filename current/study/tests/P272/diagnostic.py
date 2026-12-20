import pandas as pd,sys
exec(open('score.py').read().split('rows=[]')[0])
a.mode='local'
z=pd.read_csv('scores.csv')
z=z[z.g.isin(pd.read_csv('primary.csv').g)].merge(D[['gene','gene_n']],validate='1:1')
def score(s,t):
 if 'replay' in sys.argv:
  from Bio import pairwise2
  return pairwise2.align.localds(s,t,dict(a.substitution_matrix),-11,-1,score_only=True)
 return a.score(s,t)
assert score('AAWWW','WWWTT')==33
assert score('AAAA','WWWW')==0
x=np.eye(3)[z[['x0','x1','x2']].values.argmax(1)]
v=np.array([[score(S[k],t) for t in R[3:]] for k in z.gene_n])
m=v==v.max(axis=1,keepdims=True)
y=m/m.sum(axis=1,keepdims=True)
print('ties',sum(m.sum(1)>1),'matrix',x.T@y)
print('focal',y[z.focal].sum(0))
u=pd.DataFrame([(z.order.iloc[i[0]],delta(x[i],y[i])) for i in z.groupby('g').indices.values()])
print(u.groupby(0).mean(),u.groupby(0).mean().mean())
