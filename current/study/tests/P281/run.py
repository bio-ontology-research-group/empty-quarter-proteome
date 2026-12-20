import gzip,sys,subprocess,pandas as pd,Bio,scipy
from Bio import SeqIO
from scipy.stats import binomtest
print(sys.version,pd.__version__,Bio.__version__,scipy.__version__)
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
d=pd.read_table('targets')
s={}; h={}; families={}; coords={}
for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 i=r.id
 f=r.description.split(' family=')[1]
 assert f!=a and i not in families
 families[i]=f
 seq=str(r.seq).removesuffix('*')
 if 'partial=00' not in r.description or not seq or set(seq)-set('ACDEFGHIKLMNPQRSTVWY'):continue
 l,u,b=map(int,r.description.split(' # ')[1:4])
 if u-l+1!=3*(len(seq)+1):continue
 coords[i]=(l,u,b)
 s[i]=seq
 h[i]=sum(c in 'AILMFWVY' for c in seq)/len(seq)
print(len(families),len(s))
assert set(d.gene)<=families.keys()
rows=[]
for t in d.itertuples():
 i=t.gene
 assert families[t.gene_n]==t.family_n
 if i not in s:print('incomplete',i);continue
 assert coords[i]==(t.start,t.end,1 if t.strand=='+' else -1)
 candidates=[]
 for j in s:
  if not j.startswith(t.genome+'::') or j.rsplit('_',1)[0]==i.rsplit('_',1)[0]:continue
  x=abs(len(s[j])-len(s[i]))/len(s[i]);y=abs(h[i]-h[j])
  if x<=.25 and y<=.1:candidates.append((x+y,j))
 if len(candidates)<3:print('sparse',i,len(s[i]),len(candidates));continue
 for k,j in enumerate([i]+[j for _,j in sorted(candidates)[:5]]):
  rows.append([t.genome,t.order,k,j,len(s[j]),h[j],families[j]])
z=pd.DataFrame(rows,columns='genome order rank gene length fraction family'.split())
z.to_csv('matched',sep='\t',index=False)
print(z.genome.nunique(),z.order.nunique(),len(z))
assert z.genome.nunique()>=20 and z.order.nunique()>=5
with open('all.fa','w') as o:
 for i in z.gene:print('>'+i,s[i],'>rev'+i,s[i][::-1],sep='\n',file=o)
subprocess.run(['hmmsearch','--max','--cut_ga','--domtblout','all.tbl','../P280/model','all.fa'],stdout=open('all.log','w'),check=True)
hits=set()
for l in open('all.tbl'):
 if l.startswith('#'):continue
 t=l.split()
 if int(t[16])-int(t[15])+1>=42:hits.add(t[0])
assert hits<=set(z.gene)
z['hit']=z.gene.isin(hits)
z.to_csv('results.tsv',sep='\t',index=False)
r=z[z['rank']==0]
print(r.length.describe(),r.groupby('order').hit.agg(['sum','size']),z[z.hit].to_string(index=False))
n=r.order.nunique();k=r[r.hit].order.nunique()
print(k,n,binomtest(k,n).proportion_ci())
if k<5 or r.hit.mean()<.2:print('recurrence failed');quit()
g=z[z['rank']>0].groupby('genome').hit.mean()
v=(r.set_index('genome').hit.astype(float)-g).groupby(r.set_index('genome').order).mean()
print(v,v.mean(),binomtest(sum(v>0),sum(v!=0),alternative='greater'))
