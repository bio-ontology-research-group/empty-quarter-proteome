from Bio import AlignIO,SeqIO
import numpy as np,pandas as pd,gzip
from pathlib import Path
src=Path('../../P036')
c=pd.read_csv(src/'calls.tsv',sep='\t').query('rev==0 and complete==1')
c['genome']=c.id.str.split('::').str[0]
p=c.groupby(['genome','label']).size().unstack()
p=p[(p.M32==1)&(p.M33==1)]
b=pd.read_csv('../../P039/bins.tsv',sep='\t').set_index('genome')
assert len(p)==61 and set(p.index)<=set(b.index)
tax=pd.read_csv('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',sep='\t').set_index('genome').canonical_gtdb_r232_classification
seq={s.id:str(s.seq) for s in SeqIO.parse(gzip.open(src/'members.gz','rt'),'fasta') if s.id in set(c.id)}
def read(name,pilot=False):
 a=AlignIO.read(src/(name+'.sto'),'stockholm')
 match=np.array(list(a.column_annotations['reference_annotation']))=='x'
 assert match.sum()==151
 data={}
 for r in a:
  i,start=r.id.split('/'); start=int(start)
  if i not in seq and i!='5HXE':continue
  pp=np.array(list(r.letter_annotations['posterior_probability']))
  s=np.array(list(str(r.seq)))
  idx=(start-1+(s!='-').cumsum())[match]
  ok=np.isin(pp,['8','9','*'])[match]&np.char.isupper(s[match])
  if pilot:
   pos=np.loadtxt(src/'5HXE.num',dtype=int)[idx[45:51]-1]
   print(name,r.id,pos)
   assert ''.join(s[match][45:51])=='GTSLPE' and pos[0] in (49,208)
  else:assert ''.join(s[match][ok])==''.join(seq[i][j-1] for j in idx[ok])
  data[i,start]=np.where(ok,idx,0)
 return data
for n in ['pilotex','pilotmask']:read(n,True)
def score(a):
 keep=np.all(a!='-',axis=0)
 keep[45:51]=False
 x=a[:,keep]
 ident=(x[:2]==x[2:]).mean(axis=1)
 exp=(x[:2,:,None]==x[2:,None,:]).mean(axis=(1,2))
 return keep.sum(),*ident,ident[1]-ident[0],np.diff(ident-exp)[0]
t=np.full((4,151),'A')
assert score(t)[3]==0
t[0,45:51]='T'
assert score(t)[3]==0
t[0,51]='T'
assert np.isclose(score(t)[3],1/145)
a,m=read('allex'),read('allmask')
rows=[]
for g in p.index:
 genes=c[c.genome==g].sort_values('label')
 assert genes.mapped.sum()==2 and all(genes.order==b.at[g,'order'])
 q=[]
 for i in genes.id:
  for k in sorted(k for k in a if k[0]==i):
   z=np.where(a[k]==m[k],a[k],0)
   q.append(np.array(list('-'+seq[i]))[z])
 assert len(q)==4
 rows.append([g,tax[g].split(';')[2],b.at[g,'order'],np.array(q)])
print('pilot',rows[0][:3],score(rows[0][3]))
r=pd.DataFrame([x[:3]+[np.all(x[3]!='-',axis=0)[np.r_[0:45,51:151]].sum()] for x in rows],columns=['bin','cl','order','n'])
print(r.n.describe(),r.query('n>=60').order.nunique())
r.to_csv('coverage.tsv',sep='\t',index=False)
print('eligible',sum(r.n>=60),'of',len(r),'bins')
if (r.n>=60).mean()<.8:print("STOP. Insufficient coverage")
