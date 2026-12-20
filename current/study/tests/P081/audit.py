import pandas as pd,sys,gzip,random,Bio
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
print(sys.version,Bio.__version__,pd.__version__,flush=True)
A=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
D=pd.read_table('../P053/targets').set_index('gene_n')
T=pd.read_table('pairs')
want=set(D.index)|set(T.gene_y)
S={}
for path in ['../P053/members.gz','members.gz']:
 for r in SeqIO.parse(gzip.open(path,'rt'),'fasta'):
  if r.id in want and len(r.seq):
   s=str(r.seq).removesuffix('*')
   h=r.description.split(' # ')
   assert len(s)*3+3==int(h[2])-int(h[1])+1 and r.id not in S
   if 'partial=00' in h[-1] and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'): S[r.id]=s
print('missing',want-set(S))
def hit(q,r):
 if min(len(q),len(r))<40:return
 i,j=A.align(q,r)[0].indices
 ok=(i>=0)&(j>=0)
 n=int(ok.sum())
 if n<40 or n<.7*len(q):return
 m=sum(q[x]==r[y] for x,y in zip(i[ok],j[ok]))
 if m>=.4*n:return set(j[ok]),m
def compare(x,y,r):
 a=hit(x,r)
 if not a:return
 b=hit(y,r)
 if not b:return
 u,m=a;v,n=b
 ov=len(u&v)/min(len(u),len(v))
 cov=len(u|v)/len(r)
 flag='tandem' if ov>=.5 else 'other'
 if ov<=.1 and cov>=.8:flag='forward' if min(u)<min(v) else 'reverse'
 return flag,len(r),len(u),m,min(u)+1,max(u)+1,len(v),n,min(v)+1,max(v)+1,cov,ov
r=next(s for s in S.values() if len(s)>=300)
assert compare(r[:150],r[150:],r)[0]=='forward'
assert compare(r[:150],r[:150],r)[0]=='tandem'
assert compare(r[150:],r[:150],r)[0]=='reverse'
print('controls pass',flush=True)
if 'pilot' in sys.argv:quit()
R={i:S[i] for i in D.index if len(S[i])>=300}
rng=random.Random(81)
def shuffle(s):return ''.join(rng.sample(s,len(s)))
with open('matches','w') as f:
 for t in T.itertuples():
  if max(t.n_x,t.n_y)>=300 or not -60<=t.gap<=120 or t.gene_y not in S:continue
  x,y=S[t.gene_x],S[t.gene_y]
  assert (len(x),len(y))==(t.n_x,t.n_y)
  refs=[i for i in R if D.at[i,'g']!=t.g]
  print(t.g,len(refs),flush=True)
  for rep in range(100):
   p,q=(shuffle(x),shuffle(y)) if rep else (x,y)
   for i in refs:
    z=compare(p,q,R[i])
    if z:print(t.g,rep,i,D.at[i,'order']==D.at[t.gene_x,'order'],*z,file=f,flush=True)
