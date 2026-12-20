import gzip,subprocess,pandas as pd,numpy as np
from Bio import SeqIO
from pathlib import Path
from collections import defaultdict
def score(a,b,c):
 x=np.array([list(u) for u in (a,b,c)])
 x=x[:,np.isin(x,list('ACDEFGHIKLMNPQRSTVWY')).all(axis=0)]
 n=x.shape[1]
 if n<200:return None
 f,g=(x[:2]==x[2]).mean(axis=1)*100
 p,q=(x[:2,:,None]==x[2]).mean(axis=(1,2))*100
 return n,f,g,g-f,g-f+p-q
a,b='AC'*100,'CA'*100
assert score(a,a,a)[3]==0 and score(a,b,a)[4]==-100 and score(b,a,a)[4]==100 and score(a,a,'-'*200)==None
src=Path('../../P088')
d=defaultdict(set)
for l in open(src/'independent.dom'):
 if not l.startswith('#'):
  p,_,_,k,*_=l.split()
  d[k].add(p)
seq={r.id:str(r.seq) for r in SeqIO.parse(gzip.open(src/'seq/members.gz','rt'),'fasta') if 'partial=00;' in r.description}
loc={r.gene for r in pd.read_csv('../../P086/windows.tsv',sep='\t').itertuples() if abs(r.offset) in (1,2) and r.ko=='ko:K05343'}
G=lambda x:x.split('::')[0]
S=lambda x:x.split('__')[0]
info=pd.read_csv('../../P087/results.tsv',sep='\t').set_index('genome')
O=lambda x:info.loc[G(x),'order']
short=[k for k,s in seq.items() if len(s)<=616 and d[k]=={'Alpha-amylase'}]
long=[k for k,s in seq.items() if len(s)>616 and 'Alpha-amylase' in d[k] and len(d[k])>1]
assert len(long)==21
pairs=[(a,b) for a in short if a in loc for b in short if b not in loc and G(a)==G(b)]
hold=sorted(set(O(a) for a,b in pairs))[-2:]
Path('model').write_bytes(gzip.open('../../../literature/P088/PF00128.gz').read())
with open('in.fa','w') as f:
 for k in short+long:print('>'+k,seq[k][:480],sep='\n',file=f)
subprocess.run(['hmmalign','--outformat','A2M','-o','out.fa','model','in.fa'],check=True)
aln={r.id:''.join(c for c in str(r.seq) if c=='-' or c.isupper())[:300] for r in SeqIO.parse('out.fa','fasta')}
rows=[]
for h in (False,True):
 for a,b in pairs:
  if (O(a) in hold)!=h:continue
  for c in long:
   if O(a)==O(c) or S(a)==S(c):continue
   v=score(aln[a],aln[b],aln[c])
   if v:rows.append([O(a),G(a),b,O(c),c,info.loc[G(a),'quality'],info.loc[G(c),'quality'],len(seq[a]),len(seq[b]),*v])
 df=pd.DataFrame(rows,columns='o g k r id good refgood l m sites near far diff adjusted'.split())
 def summarize(t):
  f=t.groupby(['o','g','k','r'])[['near','far','diff','adjusted']].mean()
  f=f.groupby(level=[0,1,2]).filter(lambda x:len(x)>=5)
  f=f.groupby(level=[0,1,2]).mean().groupby(level=[0,1]).mean()
  u=f.groupby(level=0).mean()
  print(len(f),len(u),u.mean().to_dict())
  return u
 u=summarize(df)
 print(u)
df.to_csv('results.tsv',index=False,sep='\t')
print('held',hold)
print('deletion',[(i,u.drop(i)['diff'].mean()) for i in u.index])
for t in (df[df.good],df[df.good & df.refgood],df[np.maximum(df.l,df.m)<=1.1*np.minimum(df.l,df.m)],df[df.m<=df.l]):
 print(summarize(t))
