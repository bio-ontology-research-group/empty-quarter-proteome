import pandas as pd,sys,statistics
from collections import defaultdict
from Bio.SeqIO.FastaIO import SimpleFastaParser
print(sys.version,pd.__version__)
a=pd.read_table('../P198/species.tsv',index_col='mag')
b=pd.read_table('../P226/results.tsv',index_col='gene')
assert len(a)==224 and len(b)==100 and not b.rev.any()
def fits(h,n,k=8):
 return len(h)==1 and 0<=n-h[0][1]<=k
assert fits([(1,80)],88) and not fits([(1,80)],89) and not fits([(1,80),(91,170)],171)
print('pilot passed')
s=dict(SimpleFastaParser(open('../P198/hits.fa')))
def read(path):
 d=defaultdict(list)
 for l in open(path):
  if l.startswith('#'):continue
  t=l.split();i=t[0]
  if i not in b.index:continue
  x,y,u,v=map(int,t[17:21])
  assert 1<=u<=x<=y<=v<=int(t[2])==len(s[i])
  d[i].append((x,y,v))
 return {i:sorted(d[i]) for i in b.index}
ga=read('../P198/confirm.dom')
assert ga==read('../P199/ga.dom')
low=read('../P199/low.dom')
rows=[]
for i,r in b.iterrows():
 n=len(s[i]);h=[t for t in ga[i] if t[1]-t[0]>=79]
 assert h[0][0]==r.start80 and r.joint==bool(0<r.grampcut<r.start80 and 0<r.gramncut<r.start80)
 rows.append([n,len(h),n-h[-1][1],fits(h,n),fits(h,n,18),fits([(x,v) for x,y,v in h],n),fits(ga[i],n) and r.early,fits(low[i],n) and fits(h,n) and max(r.grampcut,r.gramncut)<low[i][0][0],n-r.start80-79<=8])
b[['length','matches','tail','short','space','env','anyGA','weak','minimum']]=rows
b=b.join(a[['order']],on='mag')
b.to_csv('joined.tsv',sep='\t')
def count(c,signal=b.joint):
 t=b[c&signal]
 return len(t),t.mag.nunique(),t.order.nunique(),t.cluster.nunique()
for k in ['joint','short','space','env','anyGA','weak','minimum']:
 print(k,count(b[k]))
print('all short',count(b.short,True))
for k in ['atg','first','hydro','rev']:print(k,count(b.short,b[k]))
sh=[count(b.short,b[f's{j}_'])[1] for j in range(20)]
print(sh,statistics.median(sh))
a['positive']=a.index.isin(b[b.joint].mag)
a['same']=a.index.isin(b[b.joint&b.short].mag)
for z in [a,a.query('completeness>=90 & contamination<=5')]:
 print(len(z),z.positive.sum(),z.same.sum())
 print(z.groupby('order')[['positive','same']].sum())
for o in sorted(a.order.unique()):
 z=a[a.positive&(a.order!=o)]
 print(o,z.same.sum(),len(z),z.same.mean())
print(pd.crosstab(b.matches,b['tail'].le(8),values=b.joint.astype(int),aggfunc='sum'))
