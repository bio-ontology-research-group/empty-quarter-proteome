from match import *
def compare(l,r):
 a,b=[i==j and i not in ('','-',None) for i,j in zip(l,r)]
 return int(a),int(b),int(a and b),int(l==r[::-1] and all(l))
assert compare(('a','b'),('a','b'))==(1,1,1,0)
assert compare(('a','b'),('b','a'))==(0,0,0,1)
assert compare(('a',None),('a',None))[2]==0
prev=B[B[0].isin(D.g)].groupby(7)[0].nunique()
def flank(x):return tuple(F[k] for k in P[x][1:])
out=[]
for x,y,u,v in z[['x','y','u','v']].values:
 w=[flank(i) for i in [x,y,u,v]]
 assert all(f not in ('','-') for l in w for f in l)
 if 'pilot' in sys.argv:
  for i in [x,y,u,v]:print(i,P[i],flank(i))
  print(compare(*w[:2]),compare(*w[2:]));quit()
 out.append([*compare(*w[:2]),*compare(*w[2:]),max(prev[f] for l in w for f in l)])
cols='left right both rev cleft cright cboth crev'.split()
z[cols+['maxprev']]=out
z.to_csv('scores.csv',index=False)
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col='genome')
hq=t.index[(t.checkm_completeness>=90)&(t.contamination<=5)]
for name,d in [('all',z),('rare',z[z.maxprev<=17]),('quality',z[z.g.isin(hq)&z.h.isin(hq)])]:
 m=d.groupby(['o','p'])[cols].mean()
 print(name,len(d),len(m),d[cols].sum().tolist(),m.mean().round(4).tolist())
 if name=='all':
  print(m.to_string())
  for i in sorted(set(d.o)|set(d.p)):
   q=d[(d.o!=i)&(d.p!=i)].groupby(['o','p'])[cols].mean()
   print(i,(q.both-q.cboth).mean())
