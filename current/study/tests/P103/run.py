import pandas as pd,sys,Bio,subprocess,gzip
from Bio import SeqIO
from collections import Counter
print(sys.version,pd.__version__,Bio.__version__)
def score(a,b,r):
 s=[x for x in zip(a,b,r) if set(x)<=set('ACDEFGHIKLMNPQRSTVWY')]
 n=len(s)
 if n<200:return
 c=Counter(x[2] for x in s)
 near,far=[100*sum(x[i]==x[2] for x in s)/n for i in [0,1]]
 return n,near,far,far-near,far-near-100*sum(c[y]-c[x] for x,y,z in s)/n**2
a='AC'*100;b='CA'*100
assert score(a,a,b)[3:]==(0,0) and score(a,b,b)[4]==100 and score(b,a,b)[4]==-100 and not score(a,b,'-'*200)
m=pd.read_table('../P087/results.tsv').set_index('genome')
p=pd.read_csv('../P088/calls',sep=' ',names='g k near length amy kinase both'.split())
s=p.query('length<=616 and amy==1 and kinase==0')
q=s.query('near==1').merge(s.query('near==0'),on='g')
q['order']=q.g.map(m.order)
held=sorted(q.order.unique())[-2:]
print('hold',held)
tag='all' if len(sys.argv)>1 else 'first'
if tag=='first':q=q[~q.order.isin(held)]
refs=p.query('both==1')
assert len(refs)==21
ids=set(q.k_x)|set(q.k_y)|set(refs.k)
with open(tag+'.fa','w') as f:
 for r in SeqIO.parse(gzip.open('../P088/seq/members.gz','rt'),'fasta'):
  if r.id in ids:
   assert 'partial=00;' in r.description
   print('>'+r.id,r.seq[:480],sep='\n',file=f)
subprocess.run(['hmmalign','--outformat','A2M','-o',tag+'.a2m','../P101/model',tag+'.fa'],check=True)
al={r.id:''.join(x for x in str(r.seq) if x.isupper() or x=='-')[:300] for r in SeqIO.parse(tag+'.a2m','fasta')}
assert al.keys()==ids
rows=[]
for t in q.itertuples():
 for r in refs.itertuples():
  o=m.order[r.g]
  if o==t.order or r.g.split('__')[0]==t.g.split('__')[0]:continue
  v=score(al[t.k_x],al[t.k_y],al[r.k])
  if v:rows.append([t.order,t.g,t.k_y,t.k_x,r.k,o,m.quality[t.g],t.length_x,t.length_y,*v])
df=pd.DataFrame(rows,columns='order g outside inside ref ro quality x y sites near far diff adj'.split())
df.to_csv(tag+'.tsv',sep='\t',index=False)
print(len(q),len(df),df.sites.min(),df.sites.max())
idx=['order','g','outside']
v=df.groupby(idx+['ro']).mean(numeric_only=True).reset_index()
v=v.groupby(idx).filter(lambda z:len(z)>=5).groupby(idx).mean(numeric_only=True).reset_index()
v.to_csv(tag+'.pairs',sep='\t',index=False)
for name,h in [('overall',v),('quality',v[v.quality==1]),('matched',v[v[['x','y']].max(axis=1)<=1.1*v[['x','y']].min(axis=1)]),('shorter',v[v.y<=v.x])]:
 u=h.groupby(['order','g']).mean(numeric_only=True).groupby('order').mean()
 print(name,h.g.nunique(),len(u),u[['near','far','diff','adj']].mean().tolist())
 if name=='overall':
  print(u[['diff','adj']])
  print('deletions',[u.drop(i)['diff'].mean() for i in u.index])
