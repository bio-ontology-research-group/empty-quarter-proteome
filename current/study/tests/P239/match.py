import pandas as pd,gzip,re,subprocess,platform
print(platform.python_version(),pd.__version__)
def upstream(s):return (-1,'-') if s=='+' else (1,'+')
assert upstream('-')==(1,'+') and upstream('+')==(-1,'-')
a=pd.read_table('../P235/counts.tsv').set_index('genome')
p=pd.read_table('../P237/results.tsv').set_index('genome')
x=pd.read_csv('calls.gz',sep='\t',header=None,usecols=[0,1,2,3,4,5,6,7,10],keep_default_na=False)
x.columns='bin contig idx start end strand gene fam product'.split()
assert set(x.bin)==set(p.index) and x.gene.is_unique
x=x.set_index(['bin','contig','idx']).sort_index()
assert x.index.is_unique
c=x[x.gene.isin(a.gene)|x['product'].str.contains('oxidase|reductase|dehydrogenase',case=False)]
pairs=[]
for i,r in zip(c.index,c.itertuples()):
 b,t,j=i
 d,s=upstream(r.strand)
 if not all((b,t,j+k) in x.index for k in [-2,-1,1,2]):continue
 n=x.loc[b,t,j+d]
 if n.strand!=s:continue
 gap=r.start-n.end-1 if d==-1 else n.start-r.end-1
 pairs.append((b,r.gene,n.gene,r.fam,n.fam,gap,r.end-r.start+1,n.end-n.start+1,r.product))
q=pd.DataFrame(pairs,columns='bin anchor near af nf gap al nl product'.split())
want=set(q.anchor)|set(q.near)
seq={}
with gzip.open('members.gz','rt') as f:
 for h in f:
  assert h.startswith('>')
  i=h[1:].split()[0]; z=next(f).strip()
  if i in want and 'partial=00' in h and not set(z)-set('ACDEFGHIKLMNPQRSTVWY'):
   assert i not in seq
   seq[i]=z
q=q[(q.al==3*(q.anchor.map(seq).str.len()+1))&(q.nl==3*(q.near.map(seq).str.len()+1))].copy()
q['focal']=q.anchor.isin(a.gene)
f=q[q.focal].set_index('bin')
assert f.index.is_unique and f.near.to_dict()==p.gene.to_dict() and f.af.nunique()==1
q=q[q.focal|(~q.af.isin(f.af)&~q.anchor.isin(f.near)&~q.near.isin(f.anchor)&~q.near.isin(f.near))].copy()
q['al']=q.al//3-1
q['nl']=q.nl//3-1
q=q[(q.gap-q.bin.map(f.gap)).abs().le(100)&(q.al/(q.bin.map(f.al)//3-1)).between(.5,2)].copy()
q['order']=q.bin.map(p.order)
q['held']=q.bin.map(p.held)
def charge(i):return sum(seq[i].count(z) for z in 'DEKR')/len(seq[i])
q['diag']=(q.nl/(q.bin.map(f.nl)//3-1)).between(.75,1.25)&(q.near.map(charge)-q.bin.map(f.near).map(charge)).abs().le(.05)
u=q[~q.focal]
print('feasible',len(u),u.bin.nunique(),u.order.nunique(),flush=True)
assert u.bin.nunique()>=30 and u.order.nunique()>=10
def scan(name,z):
 with open(name+'.fa','w') as o:
  for i,s in z.items():print('>'+i,s,sep='\n',file=o)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.dom','../P237/profile',name+'.fa'],stdout=open(name+'.log','w'),check=True)
 return hits(name+'.dom')
def hits(path):return {r[0] for l in open(path) if not l.startswith('#') for r in [l.split()] if int(r[16])-int(r[15])>=63}
i=open('../P236/labels.tsv').readline().split()[0]
assert scan('pilot',{i:seq[i],'reverse':seq[i][::-1]})=={i}
h=scan('all',{i:seq[i] for i in q.near})
assert h&set(f.near)==hits('../P237/all.dom')
q['hit']=q.near.isin(h)
q.to_csv('pairs.tsv',sep='\t',index=False)
