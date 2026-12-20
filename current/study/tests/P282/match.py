from fractions import Fraction
import pandas as pd, gzip, Bio, collections
from Bio import SeqIO
print(Bio.__version__)
w=pd.read_table('windows.tsv',dtype={'partial':str})
n=w[w.offset!=0].drop_duplicates('gene')
s={}; buckets=collections.defaultdict(list)
for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 i=r.id
 a=str(r.seq).removesuffix('*')
 assert i not in s
 if not a or set(a)-set('ACDEFGHIKLMNPQRSTVWY'):continue
 k=(i.split('::')[0],r.description.split(' # ')[3],r.description.split('partial=')[1][:2])
 s[i]=(a,len(a),sum(x in 'AILMFWVY' for x in a),k)
 buckets[k].append(i)
rows=[]
for r in n.itertuples():
 i=r.gene
 if i not in s: print('excluded',i);continue
 _,l,h,k=s[i]
 assert k==(r.genome,'1' if r.strand=='+' else '-1',r.partial)
 z=[]
 for j in buckets[k]:
  if i.rsplit('_',1)[0]==j.rsplit('_',1)[0]:continue
  x=Fraction(abs(l-s[j][1]),l);y=abs(Fraction(h,l)-Fraction(s[j][2],s[j][1]))
  if x<=.25 and y<=Fraction(1,10):z.append((x+y,j))
 rows.append([i,r.genome,r.order,r.partial,l,min(z)[1] if z else ''])
t=pd.DataFrame(rows,columns='gene genome order flag length control'.split())
t.to_csv('pairs.tsv',sep='\t',index=False)
u=t[t.control!='']
q=u[u.flag!='00']
print(len(t),len(u),len(q),q.genome.nunique(),q.order.value_counts())
if q.genome.nunique()>=7 and q[q.order.str.len()>3].order.nunique()>=5:
 with open('all.fa','w') as f:
  for i in sorted(set(t[t.flag!='00'].gene)|set(u.gene)|set(u.control)):
   print('>'+i,s[i][0],'>rev'+i,s[i][0][::-1],sep='\n',file=f)
