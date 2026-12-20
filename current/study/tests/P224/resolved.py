from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO,AlignIO
import numpy as np,pandas as pd, subprocess as sp,sys
from scipy.spatial.distance import cdist
refs=['3AB8','2JAX','1MJH','1JMV'][:1 if 'pilot' in sys.argv else 4]
seq={};atoms={}
for k in refs:
 d=MMCIF2Dict('../../literature/'+('P093' if k=='1JMV' else 'P224')+'/'+k+'.cif')
 seq[k]=d['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n','')
 atoms[k]=pd.DataFrame({i.split('.')[1]:v for i,v in d.items() if i.startswith('_atom_site.')}).query("auth_asym_id=='A' and type_symbol!='H'")
def fa(f,s):
 with open(f,'w') as o:
  for k,v in s.items(): print('>'+k,v,sep='\n',file=o)
def hits(f):
 h={}
 for line in open(f):
  if line.startswith('#'):continue
  a=line.split(); h.setdefault(a[0],[]).append((int(a[17])-1,int(a[18])))
 return {k:min(v) for k,v in h.items()}
model='../P094/model'
fa('refs.fa',dict(seq,reverse=seq['3AB8'][::-1]))
sp.run(['hmmsearch','--cut_ga','--domtblout','refs.dom',model,'refs.fa'],stdout=sp.DEVNULL,check=True)
h=hits('refs.dom');print(h);assert set(h)==set(refs)
def align(s,h):
 fa('ranges.fa',{k:v[slice(*h[k])] for k,v in s.items()})
 with open('a.sto','w') as o:sp.run(['hmmalign',model,'ranges.fa'],stdout=o,check=True)
 m={}; idx={}
 for r in AlignIO.read('a.sto','stockholm'):
  i=h[r.id][0]; j=0; m[r.id]={};idx[r.id]={}
  for x,rf in zip(str(r.seq),''.join(l.split()[-1] for l in open('a.sto') if l.startswith('#=GC RF'))):
   i+=x.isalpha();j+=rf!='.'
   if rf!='.' and x.isalpha(): m[r.id][j]=x;idx[r.id][i]=j
  assert j==140 and i==h[r.id][1]
 return m,idx
m,idx=align(seq,h)
cs=[]
for k in refs[:2]:
 a=atoms[k];p=a[a.label_seq_id.isin(list(map(str,idx[k])))]
 def xyz(x):return x[['Cartn_'+i for i in 'xyz']].values.astype(float)
 cc=[]
 for l,g in a.query("label_comp_id=='ATP'").groupby('auth_seq_id'):
  z=set(p[cdist(xyz(p),xyz(g)).min(1)<=4.5].label_seq_id.astype(int))
  c={idx[k][i] for i in z};print(k,l,sorted(z),sorted(c));cc.append(c)
 cs.append(max(cc,key=len))
if len(refs)==1:quit()
a,b,u,v=refs
C=cs[0]&cs[1];B=(m[a].keys()&m[b].keys())-cs[0]-cs[1]
for k in refs[:2]:
 observed=set(atoms[k].label_seq_id)
 B=B&{j for i,j in idx[k].items() if str(i) in observed}
print('contact',sorted(C),'background',len(B))
assert len(C)>=6
def score(x,y):
 out=[]
 for s in C,B:
  t=s&m[x].keys()&m[y].keys()
  if len(t)<.75*len(s):return None
  out.extend([len(t)]+[np.mean([m[k][j]==m[r][j] for j in t for r in (a,b)]) for k in (x,y)])
 n,f,g,l,i,j=out
 return out+[f-g,i-j,f-g-i+j]
r=score(u,v);print('control',r);assert r and r[-1]>=.10
if 'controls' in sys.argv:quit()
pairs=pd.read_table('../P094/pairs.tsv')
keys=set(pairs.target)|set(pairs.control)
s={r.id:str(r.seq) for r in SeqIO.parse('../P094/all.fa','fasta') if r.id in keys}
m.update(align(s,hits('../P094/all.dom'))[0])
df=pairs.join(pd.DataFrame([score(x,y) or [np.nan]*9 for x,y in zip(pairs.target,pairs.control)],columns='nc tc cc nb tb cb contact background diff'.split()))
df.to_csv('resolved.tsv',index=False,sep='\t')
df=df.dropna();print(len(df),df.order.nunique(),df.family.nunique())
assert len(df)>=25 and df.order.nunique()>=6 and df.family.nunique()>=5
for key in ['order','family']:
 t=df.groupby(key)[['contact','background','diff']].mean()
 print(t,t.mean(),(t['diff'].sum()-t['diff'])/(len(t)-1))
 if key=='order':print(np.percentile(np.random.default_rng(224).choice(t['diff'],(10000,len(t))).mean(1),[2.5,97.5]))
