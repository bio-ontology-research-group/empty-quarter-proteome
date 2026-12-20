from geometry import *
import pandas as pd,gzip,sys
pos=np.c_[u[i,:2],v[j,:2]].astype(int)-1
def sites(t):
 a,b=[dict(zip(*align.align(s,t)[0].indices)) for s in refs]
 return [''.join(t[a[p]] if a[p]==b[q] and a[p]>=0 else '-' for p,q in pair) for pair in [pos[:,:2],pos[:,2:]]]
def mask(*args):
 return np.all([np.array(list(s))!='-' for pair in args for s in pair],axis=0)
for t in refs:
 print(sites(t),sites(t[::-1]))
 assert mask(sites(t)).all() and mask(sites(t[::-1])).sum()<12
if __name__=='__main__' and len(sys.argv)==1:quit()
seq={};fam={}
for line in gzip.open('../P170/members.gz','rt'):
 if line.startswith('>'):
  k=line.split()[0][1:]
  if len(line.split())==1:f=k
 else:seq[k]=line.strip();fam[k]=f
df=pd.read_table('../P170/sites.tsv').query('mapped==1 and ctrlMapped==1').copy()
assert len(df)==244 and df.middle.str.split('::').str[0].is_unique
for c in ['upstream','ctrl']:
 df[c+'Family']=df[c].map(fam)
 df[c+'Size']=df[c].map(seq).map(len)
print(df.groupby('split').size())
for rule in ['paired==1','upstreamFamily!=ctrlFamily','abs(upstreamSize-ctrlSize)<=25','flagged==0']:
 df=df.query(rule).copy()
 print(rule,df.groupby('split').size().tolist())
assert not set(df.query('split==1').order)&set(df.query('split==0').order)
S={k:sites(seq[k]) for k in set(df.upstream)|set(df.ctrl)}
df['coverage']=[mask(S[a],S[b]).sum() for a,b in zip(df.upstream,df.ctrl)]
for c in ['upstream','ctrl']:df[c+'Sites']=df[c].map(S)
df.to_csv('coverage.tsv',sep='\t',index=False)
print(pd.crosstab(df.coverage,df.split))
train,test=[df.query('coverage>=12 and split==@z') for z in [0,1]]
for x in [train,test]:print(len(x),x.order.value_counts())
if min(len(x) for x in [train,test])<30 or min(x.order.nunique() for x in [train,test])<5:sys.exit('coverage stop')
