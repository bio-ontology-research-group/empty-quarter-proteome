import pandas as pd,gzip,subprocess
print(pd.__version__)
q=pd.read_table('coverage.tsv').query('matched==1').copy()
assert q.bin.nunique()>=30 and q.order.nunique()>=10 and q.groupby(q.copies==1).order.nunique().min()>=5
want=set(q.near)|set(q.other)
seq={}
with gzip.open('members.gz','rt') as f:
 for h in f:
  s=next(f).strip()
  if h[1:].strip() in want:seq[h[1:].strip()]=s
def calc(name,x):
 u=x.groupby(['order','bin','focal']).delta.mean().groupby(level=[0,1]).mean().groupby(level=0).mean()*100
 u.to_csv(name+'.tsv',sep='\t')
 v=(u.sum()-u)/(len(u)-1)
 print(name,len(x),x.bin.nunique(),len(u),x.focal.nunique(),x[x.A].focal.nunique(),x.alt.nunique(),x[x.B].alt.nunique(),u.mean(),v.min(),v.max(),(u>0).sum(),(u<0).sum(),flush=True)
for name,mask in [('single',q.copies==1),('multi',q.copies>1)]:
 x=q[mask]
 with open(name+'.fa','w') as f:
  for i in sorted(set(x.near)|set(x.other)):print('>'+i,seq[i],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.dom','../P237/profile',name+'.fa'],stdout=open(name+'.log','w'),check=True)
 hits={r[0] for s in open(name+'.dom') if not s.startswith('#') for r in [s.split()] if int(r[16])-int(r[15])>=63}
 q.loc[mask,'A']=x.near.isin(hits)
 q.loc[mask,'B']=x.other.isin(hits)
 q.loc[mask,'delta']=x.near.isin(hits).astype(int)-x.other.isin(hits).astype(int)
 calc(name,q[mask])
q.to_csv('results.tsv',sep='\t',index=False)
calc('all',q)
calc('clean',q[~q.flag])
calc('diag',q[q.diag==1])
