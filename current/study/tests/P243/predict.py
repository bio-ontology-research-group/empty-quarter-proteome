import pandas as pd,numpy as np,gzip,sys,subprocess,Bio,os
from Bio import SeqIO
from fractions import Fraction as F
from collections import Counter
sys.path.insert(0,'../P241')
from domains import profiles
print(sys.version,pd.__version__,np.__version__,Bio.__version__)
def scan(tag,d):
 with open(tag+'.fa','w') as f:
  for i in sorted(set(d.near)):print('>'+i,seq[i],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',tag+'.dom','../P237/profile',tag+'.fa'],stdout=open(tag+'.log','w'),check=True)
 h={r[0] for line in open(tag+'.dom') if line[0]!='#' for r in [line.split()] if int(r[16])-int(r[15])>=63}
 return d.near.isin(h)
m=pd.concat(pd.read_table('../P046/'+str(i)+'.tsv') for i in [-1,0,1]).set_index('gene')
tax=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
dual=profiles('../P241/pool')[0]&set(m.index)
c=pd.read_csv('../P241/candidates.gz',sep=' ',header=None,names='gene near af nf gap a b'.split()).set_index('gene')
c=c[c.index.isin(dual)].join(m)
assert c.index.is_unique and c.af.nunique()==1
want=set(c.index)|set(c.near)
with gzip.open('../P241/members.gz','rt') as f:
 seq={}
 for h in f:
  s=next(f).strip()
  if h[1:].strip() in want:seq[h[1:].strip()]=s
c=c[(c.a==3*(c.index.map(seq).str.len()+1))&(c.b==3*(c.near.map(seq).str.len()+1))]
assert c.genome.nunique()==231
c=c[~c.flag].copy()
al={r.id:str(r.seq).upper() for r in SeqIO.parse('../P046/all.aln','fasta')}
assert all(al[i].replace('-','')==seq[i] for i in c.index)
r=c[c.copies==1].copy()
q=c[c.copies>1].copy()
old=pd.read_table('../P239/pairs.tsv').query('focal').set_index('anchor')
r['hit']=scan('train',r)
assert r.hit.nunique()==2 and (r.hit==old.loc[r.index,'hit']).all()
print('reference',len(r),r.hit.sum(),'query',len(q),q.genome.nunique(),q.order.nunique())
c[['genome','order','copies','near']].to_csv('panel.tsv',sep='\t')
aa={i:np.frombuffer(al[i].encode(),'S1') for i in c.index}
cnt={i:Counter(seq[i]) for i in c.index}
tx={i:tax[g].split(';') for i,g in c.genome.items()}
out=[]
for i,x in q.iterrows():
 v=[]
 for j,y in r.iterrows():
  if x.order==y.order:continue
  mask=(aa[i]!=b'-')&(aa[j]!=b'-')
  n=int(mask.sum());a,b=len(seq[i]),len(seq[j])
  if n*10<7*max(a,b):continue
  z=F(int((aa[i][mask]==aa[j][mask]).sum()),n)
  if z>=F(95,100):continue
  comp=F(sum(abs(cnt[i][k]*b-cnt[j][k]*a) for k in set(cnt[i])|set(cnt[j])),a*b)+F(abs(a-b),max(a,b))
  t=len(os.path.commonprefix([tx[i],tx[j]]))
  v.append((-z,comp,-t,j))
 if len({r.at[u[3],'hit'] for u in v})!=2:continue
 ids=[min((u[k],u[3]) for u in v)[1] for k in range(3)]
 out.append([i,x.genome,x.order,x.near,*ids,*[r.at[j,'hit'] for j in ids]])
d=pd.DataFrame(out,columns='gene bin order near s c t identity composition taxonomy'.split())
d.to_csv('pred.tsv',index=False,sep='\t')
print('eligible',len(d),d.bin.nunique(),d.order.nunique())
