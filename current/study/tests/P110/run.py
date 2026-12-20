import gzip,sys,numpy as np,pandas as pd
print(sys.version,np.__version__,pd.__version__)
B='F38Dr3__single_SemiBin_96::F38Dr3_87927_42'
C='48Sr2__self_SemiBin_567::48Sr2_1756395_2'
A,b,c='ko:K06718','ko:K00836','ko:K06720'
def test(rows):
 bs=[x for x in rows if x[7]==B]
 cs=[x for x in rows if x[7]==C]
 def ko(x,k):return k in x[13].split(',')
 if not len(bs)==len(cs)==sum(ko(x,c) for x in rows)==1:return [0]*8
 y,z=bs[0],cs[0]
 assert ko(z,c)
 pool=[x for x in rows if x[7]!=B and 'aminotransferase' in x[10].lower()]
 def length(x):return int(x[4])-int(x[3])+1
 other=min(pool,key=lambda x:(abs(length(x)-length(y)),x[6]),default=None)
 d={int(x[2]):x for x in rows if x[1]==z[1]}
 assert len(d)==sum(x[1]==z[1] for x in rows)
 def rel(i):return d.get(int(z[2])+i*(1 if z[5]=='+' else -1))
 u,v=rel(-2),rel(-1)
 full=all(rel(i) for i in [-2,-1,1,2])
 same=bool(u and v and u[5]==v[5]==z[5])
 hit=same and ko(u,A) and v==y and ko(y,b)
 rev=same and ko(v,A) and u==y and ko(y,b)
 ctrl=same and ko(u,A) and v==other
 return list(map(int,[1,full,ko(y,b),hit,hit and [x[13] for x in [u,v,z]]==[A,b,c],rev,other!=None,ctrl]))
def gene(pos,f,k,strand='+'):
 return ['g','s',pos,'1','300',strand,str(pos),f,'','','','','',k]
a1,b1,c1=[gene(i,f,k) for i,(f,k) in enumerate([('a',A),(B,b),(C,c)],1)]
assert test([a1,b1,c1])[3:6]==[1,1,0]
assert test([gene(3,'a',A,'-'),gene(2,B,b,'-'),gene(1,C,c,'-')])[3]
assert not test([a1,b1,gene(4,C,c)])[3]
assert not test([a1,gene(2,'other',b),c1])[3]
assert not test([a1,gene(2,B,b,'-'),c1])[3]
assert test([gene(1,B,b),gene(2,'a',A),c1])[3:6]==[0,0,1]
print('controls pass')
data={l.split()[0]:l.split()[1:] for l in open('species')}
rows={g:[] for g in data}
for l in gzip.open('../P108/bins.gz','rt'):
 r=l.rstrip().split('\t')
 if r[0] in data:rows[r[0]].append(r)
with open('results.tsv','w') as f:
 print('bin discovery order quality unique flanks B_KO hit exact reverse matched control',file=f)
 for g,x in rows.items():print(g,*data[g],*test(x),file=f)
r=pd.read_csv('results.tsv',sep=' ')
for s in (r[r.discovery==1],r[r.discovery==0],r,r[r.quality==1],r[r.flanks==1]):
 print(len(s),s.iloc[:,4:].sum().to_dict())
 h=s.groupby('order').hit.agg(['sum','size'])
 loo=(s.hit.sum()-h['sum'])/(len(s)-h['size'])
 print('omit',loo.min(),loo.max())
h=r.groupby('order').hit.agg(['sum','size'])
print(h)
x=h.values[np.random.default_rng(110).integers(len(h),size=(20000,len(h)))].sum(axis=1)
print('sensitivity including unnamed as one group',np.quantile(x[:,0]/x[:,1],[.025,.975]))
