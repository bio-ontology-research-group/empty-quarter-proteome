import pandas as pd,sys
print(sys.version,pd.__version__)
def read(p):return pd.read_table('../'+p+'.tsv',index_col='gene')
p=read('P243/panel')
d=read('P243/results')
a=read('P245/choices')
assert p.index.is_unique and d.index.equals(p[p.copies>1].index) and set(a.index)==set(d.index)
spans={}
for file in ['train','test']:
 for line in open('../P243/'+file+'.dom'):
  if line.startswith('#'):continue
  r=line.split()
  assert r[4]=='PF01638.24' and int(r[5])==91 and float(r[13])>=20.8
  spans[r[0]]=max(spans.get(r[0],0),int(r[16])-int(r[15])+1)
p['span']=p.near.map(spans).fillna(0).astype(int)
assert p.loc[p.genome=='V15Sr1__self_SemiBin_1988','span'].item()==51
def score(v):
 r=v.groupby(level=0).mean()
 z=r.mean()
 return [*r.s,*z,z.s-max(.5,z.c,z.t)]
out=[]
for k in [64,1]:
 h=p.span>=k
 y=h.loc[d.index]
 if k==64:assert y.equals(d.hit) and y.sum()==53 and h.sum()==110
 print(k,'ref query',h.sum()-y.sum(),y.sum())
 print(d.groupby(y)[['bin','order']].nunique())
 assert len(y)==111 and d.groupby(y).bin.nunique().min()>=10 and d.groupby(y).order.nunique().min()>=5
 for label,b in [('order',d),('class',a)]:
  z=d[['order','bin']].assign(hit=y)
  for c in 'sct':
   assert p.loc[b[c]].copies.eq(1).all()
   z[c]=b[c].map(h).eq(y)
  v=z.groupby(['hit','order','bin'])[['s','c','t']].mean().groupby(level=[0,1]).mean()
  assert score(v.assign(s=v.index.get_level_values(0)))[2]==.5
  l=score(v)
  if k==64 and label=='order':assert round(l[2],3)==.823
  print(label,l)
  out.append([k,label,'all',*l])
  if label=='order':
   for o in sorted(d.order.unique()):out.append([k,label,o,*score(v.drop(o,level=1))])
q=pd.DataFrame(out,columns='cut split omit neg pos identity comp tax gain'.split())
q.to_csv('scores.tsv',sep='\t',index=False)
print(q.query("cut==1 and omit!='all'").iloc[:,3:].agg(['min','max']))
short=p[p.span.between(1,63)]
short.to_csv('short.tsv',sep='\t')
print(short[['copies','span']])
tax=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';').str[4]
r=p.query('copies==1').assign(f=p.genome.map(tax),hit=h)
r=r[~r.f.isin(['f__','f__NA'])].dropna()
assert len(r)==124
f=r.groupby('f').hit.nunique()
print('mixed',sum(f==2),r[r.f.isin(f[f==2].index)].order.nunique())
from Bio import SeqIO
from itertools import combinations
al={x.id:str(x.seq).upper() for x in SeqIO.parse('../P046/all.aln','fasta')}
for b in (a,d):assert not set(b[['s','c','t']].values.flatten())&set(short.index)
for k in (64,1):
 pairs=[]
 for f,g in r.groupby('f'):
  for i,j in combinations(g.index,2):
   if (r.at[i,'span']>=k)==(r.at[j,'span']>=k):continue
   x,y=al[i],al[j]
   m=sum(u==v!='-' for u,v in zip(x,y))
   n=sum('-' not in z for z in zip(x,y))
   pairs.append((i,j,m/n,n/max(len(s.replace('-','')) for s in [x,y])))
 t=pd.DataFrame(pairs,columns=['i','j','identity','coverage'])
 print(k,len(t),t.coverage.min(),t.identity.max(),len(t.query('coverage>=.7 and identity>=.7')))
 t.to_csv(str(k)+'.tsv',sep='\t',index=False)
