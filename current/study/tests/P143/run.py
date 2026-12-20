import pandas as pd
from statistics import median
keys=['ko:K'+s for s in '06718 00836 06720 10674'.split()]
def gaps(w):
 strand=w[0][0]
 q=[w[i if strand=='+' else -i] for i in [-2,-1,0,1]]
 if any(s!=strand or k not in ko.split(',') for (s,ko,a,b),k in zip(q,keys)):return
 return [max(x[2],y[2])-min(x[3],y[3])-1 for x,y in zip(q,q[1:])],all(k==v and (b-a+1)%3==0 for (_,v,a,b),k in zip(q,keys))
for sign,s in [(1,'+'),(-1,'-')]:
 w={i*sign:(s,k,100+i*sign*8,108+i*sign*8) for i,k in zip(range(-2,2),keys)}
 assert gaps(w)==([-1]*3,True)
 w[0],w[sign]=w[sign],w[0]
 assert gaps(w)==None
x=pd.read_table('../P040/windows',keep_default_na=False)
y=pd.read_table('../P064/results.tsv').query('abc and local>0')
assert len(y)==231
rows=[]
for r in y.itertuples():
 h=x[(x.genome==r.genome)&(x.contig==r.contig)&(x.focal_index==r.idx)]
 assert len(h)==11
 w={a.offset:(a.strand,a.ko,a.start,a.end) for a in h.itertuples()}
 if not rows: print(w,gaps(w))
 if r.order=='o__' or not gaps(w):continue
 (a,b,c),ok=gaps(w)
 rows.append((r.genome,r.order,a,b,c,c-max(a,b),bool(ok and r.pass90)))
z=pd.DataFrame(rows,columns='bin order AB BC CD delta strict'.split())
z.to_csv('bins.tsv',sep='\t',index=False)
for name,t in [('all',z),('strict',z[z.strict])]:
 m=t.groupby('order').delta.median()
 m.to_csv(name+'.tsv',sep='\t')
 print(name,len(t),len(m),sum(m>0),median(m))
 print(t.iloc[:,2:6].median(),(t.iloc[:,2:6]<0).sum(),sum(t.delta>0))
 u=[(median(m.drop(i)),(m.drop(i)>0).mean()) for i in m.index]
 print([(min(a),max(a)) for a in zip(*u)])
