import pandas as pd, gzip, networkx as nx, sys
from scipy.stats import binom
print(sys.version,pd.__version__,nx.__version__,binom.sf(11,16,.5),binom.sf(11,16,.8))
def partner(w,g,c,i,s):
 a=w[g,c,i+(1 if s=='+' else -1)]
 assert a[0]==s and a[1]=='Usp'
 return a[2]
def maximum(edges):
 G=nx.Graph()
 G.add_edges_from(sorted(edges))
 return sorted(sorted(p) for p in nx.max_weight_matching(G,maxcardinality=True))
toy={('a','c',i):(s,'Usp',i) for i,s in [(1,'-'),(3,'+')]}
assert partner(toy,'a','c',2,'+')==3 and partner(toy,'a','c',2,'-')==1
try:partner(toy,'a','c',4,'-')
except AssertionError:pass
else:raise ValueError
assert len(maximum([('A','x'),('B','x')]))==1
p='../../../analysis/sorting_draft/inputs/'
tax=pd.read_table(p+'taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';').str[3].to_dict()
ban=set(open('../P094/genomes').read().split())
x=pd.read_table('../P058/copies.tsv').query('f == True').copy()
x['one']=~x.g.duplicated(False)
w={(a[0],a[1],int(a[2])):(a[5],a[14],a[7]) for a in (l.rstrip('\n').split('\t') for l in gzip.open('../P058/window.gz','rt'))}
x=x[x.hit.eq(1)&~x.g.isin(ban)].copy()
x['u']=[partner(w,r.g,r.c,r.i,r.strand) for r in x.itertuples()]
assert all(tax[r.g]==r.order for r in x.itertuples())
x=x[x.order.ne('o__')]
fam=set(x.u)
open("families","w").writelines(k+"\n" for k in sorted(fam))
if "list" in sys.argv:quit()
car={}
for l in gzip.open(p+'og_by_species.tsv.gz','rt'):
 k,b,gs=l.rstrip('\n').split('\t')
 if k in fam:
  print(k,b,len(gs.split(','))) if k in car or b!='0' else None
  car.setdefault(k,set()).update(gs.split(','))
print('mapped',len(car),len(fam))
assert all(r.g in car[r.u] for r in x.itertuples())
def bound(y,name):
 rows=[]
 for (o,k),z in y.groupby(['order','u']):
  controls={g for g in car[k]-ban-set(x.g[x.u==k]) if tax.get(g)==o}
  rows.append([o,k,len(z),len(controls),','.join(sorted(controls))])
 a=pd.DataFrame(rows,columns=['order','family','targets','controls','ids'])
 a.to_csv(name+'.tsv',sep='\t',index=False)
 b=a[a.controls>0]
 m=maximum(zip(b.order,b.family))
 print(name,len(y),y.g.nunique(),y.order.nunique(),y.u.nunique(),len(a),len(b),b.order.nunique(),b.family.nunique(),len(m))
 print(m)
 return len(m)
if bound(x[x.one&x.full&x.strict],'primary')<16:bound(x,'expanded')
