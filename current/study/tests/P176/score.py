import pandas as pd,numpy as np,sys,gzip,itertools
print(sys.version,pd.__version__,np.__version__)
s=pd.read_csv('sites.csv')
assert len(s)==160 and not s.isna().any().any() and not (s=='-').any().any()
x=s.query('focal==1').merge(s.query('focal==0'),on=['g','order','hq'],validate='1:1')
print(len(x),sum(x.A_x==x.A_y))
cols='A_x F_x A_y F_y'.split()
for k in cols:print(k,x[k].value_counts().tolist())
for label,t in [('main',x),('quality',x[x.hq]),('strand',x[x.same_x*x.same_y==1]),('span',x[(x.span_y/x.span_x).between(.8,1.2)])]:
 orders=sorted(t.order.unique())
 print(label,len(t),len(orders))
 parts=[]
 for k in cols:
  p=pd.crosstab(t.order,t[k],normalize='index').values
  parts.append(p@p.T)
 a,b,c,d=parts
 z=np.stack([a,b,c,d,a-b,c-d,a-b-c+d],axis=2)
 i,j=np.triu_indices(len(a),1)
 print('A F controlA controlF drop ctrlDrop excess',z[i,j].mean(0))
 if len(a)>2:
  loo=np.array([z[i,j][(i!=k)&(j!=k)].mean(0) for k in range(len(a))])
  print(loo.min(0),loo.max(0))
sys.path.insert(0,'../P055')
from cohort import src,B
w={}
for line in gzip.open(src+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if line.startswith(B+'\t'):
  r=line.split('\t');w[r[1],int(r[4])]=r
for r in x.itertuples():
 b=w[r.g,0];assert b[9]==r.b_x
 for i,g,f in [(3,r.a_x,r.A_x),(4,r.f_x,r.F_x)]:
  assert w[r.g,i if b[8]=='+' else -i][9:11]==[g,f]
print('all marker ATPase and downstream IDs and families verified')
