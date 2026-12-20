import pandas as pd,numpy as np,sys,Bio,os
from Bio import SeqIO
from fractions import Fraction as F
from collections import Counter
print(sys.version,pd.__version__,np.__version__,Bio.__version__)
def ok(x,y,k):return x[3]!=y[3] and (not k or x[2]!=y[2])
assert ok('1234','1235',0) and not ok('1234','1235',1) and ok('1234','1245',1)
p=pd.read_table('../P243/panel.tsv',index_col=0)
d=pd.read_table('../P243/results.tsv',index_col=0)
tax=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
tx={i:tax[g].split(';') for i,g in p.genome.items()}
assert all(len(x[2])>3 and x[3][3:]==p.at[i,'order'] for i,x in tx.items())
d['cl']=[tx[i][2] for i in d.index]
ref=p[p.copies==1]
h={r[0] for line in open('../P243/train.dom') if not line.startswith('#') for r in [line.split()] if int(r[16])-int(r[15])>=63}
hit=ref.near.isin(h)
al={r.id:str(r.seq).upper() for r in SeqIO.parse('../P046/all.aln','fasta')}
aa={i:np.frombuffer(al[i].encode(),'S1') for i in p.index}
cnt={i:Counter(al[i].replace('-','')) for i in p.index}
def run(k):
 rows=[]
 for i in d.index:
  v=[]
  for j in ref.index:
   if not ok(tx[i],tx[j],k):continue
   mask=(aa[i]!=b'-')&(aa[j]!=b'-')
   n=int(mask.sum());a,b=cnt[i].total(),cnt[j].total()
   if n*10<7*max(a,b):continue
   z=F(int((aa[i][mask]==aa[j][mask]).sum()),n)
   if z>=F(95,100):continue
   comp=F(sum(abs(cnt[i][t]*b-cnt[j][t]*a) for t in set(cnt[i])|set(cnt[j])),a*b)+F(abs(a-b),max(a,b))
   v.append((-z,comp,-len(os.path.commonprefix([tx[i],tx[j]])),j))
  if len({hit.at[u[3]] for u in v})==2:rows.append([i,*[min((u[t],u[3]) for u in v)[1] for t in range(3)]])
 return pd.DataFrame(rows,columns=['gene','s','c','t']).set_index('gene')
cols=['s','c','t']
def score(x):
 z=d.loc[x.index,['hit','order','bin']].copy()
 for c in cols:z[c]=x[c].map(hit)==z.hit
 a=z.groupby(['hit','order','bin'])[cols].mean().groupby(level=[0,1]).mean().groupby(level=0).mean()
 return [*a.s,*a.mean()]
r=run(0)
assert r.equals(d[cols]) and d.hit.nunique()==2
print('prior',score(r))
x=run(1)
print('eligible',len(x),d.cl.nunique(),d.groupby('hit').cl.nunique())
if len(x)!=111 or d.cl.nunique()<5 or d.groupby('hit').cl.nunique().min()<3:sys.exit()
x.to_csv('choices.tsv',sep='\t')
z=pd.DataFrame([score(x)]+[score(x[d.cl!=c]) for c in sorted(set(d.cl))],columns=['negative','positive',*cols],index=['all',*sorted(set(d.cl))])
print(z)
print('changed refs', (r!=x).sum(),'changed predictions', (r.s.map(hit)!=x.s.map(hit)).sum())
assert ((z.s>=.7)&(z.negative>=.6)&(z.positive>=.6)&(z.s>z.c)&(z.s>z.t)).all()
z.to_csv('scores.tsv',sep='\t')
