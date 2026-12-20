from itertools import combinations,product
from collections import Counter,defaultdict
from statistics import mean
import csv,ast,subprocess,Bio,sys
from Bio import SeqIO
def ident(x,y):
 assert len(x)==len(y)
 n=len(x)
 return sum(a==b for a,b in zip(x,y))/n
def comp(x,y):
 a,b=Counter(x),Counter(y)
 return sum(a[k]*b[k] for k in a)/len(x)**2
def contrast(x,y,f):
 return [mean(f(x[i],y[i^j]) for i in range(2)) for j in range(2)]
x=['AG','GA']
assert contrast(x,x,ident)==[1,0] and contrast(x,x[::-1],ident)==[0,1] and contrast(x,x,comp)==[.5,.5] and contrast(x,['AG']*2,ident)==[.5,.5]
print('pilot passed',sys.version,Bio.__version__)
def rows(f):return csv.DictReader(open(f),delimiter='\t')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in rows('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
chosen={}
for r in sorted(rows('../P031/calls.tsv'),key=lambda r:r['gene']):
 if r['complete']=='True':chosen.setdefault(r['order'],r)
seq=SeqIO.to_dict(SeqIO.parse('../P031/real.fa','fasta'))
cl=[]
with open('parts.fa','w') as f,open('panel','w') as p:
 for i,(order,r) in enumerate(chosen.items()):
  g=r['gene']; t=tax[r['genome']]
  assert order==t[3] and 'partial=00' in seq[g].description
  cl.append(t[2]);print(i,order,t[2],g,file=p)
  for j,(a,b) in enumerate(ast.literal_eval(r['DUF'])):
   print('>'+str(2*i+j),str(seq[g].seq[a-1:b]),sep='\n',file=f)
subprocess.run(['hmmalign','--outformat','A2M','-o','aligned','domain.hmm','parts.fa'],check=True)
al={int(r.id):''.join(a for a in str(r.seq) if a.isupper() or a=='-') for r in SeqIO.parse('aligned','fasta')}
assert all(len(a)==121 for a in al.values())
pos=[k for k in range(10,111) if all(a[k]!='-' for a in al.values())]
N=len(cl);print(N,len(pos),Counter(cl));assert N>=8 and len(pos)>=70
cores=[[''.join(al[2*i+j][k] for k in pos) for j in range(2)] for i in range(N)]
d={};cc=defaultdict(list);raw=[]
with open('pairs','w') as f:
 for i,j in combinations(range(N),2):
  a,b=contrast(cores[i],cores[j],ident);c,e=contrast(cores[i],cores[j],comp)
  z=d[i,j]=a-b-c+e
  print(i,j,a,b,c,e,z,file=f);raw.append((a,b,c,e))
  if cl[i]!=cl[j]:cc[tuple(sorted([cl[i],cl[j]]))].append(z)
print('direct swapped expected direct swapped',*map(mean,zip(*raw)))
loo=[mean(z for ij,z in d.items() if i not in ij) for i in range(N)]
print('adjusted',mean(d.values()),sum(v>0 for v in d.values()),len(d),'loo',min(loo),max(loo))
print('between',len(cc),mean(map(mean,cc.values())))
print('tail',sum(sum(z*s[i]*s[j] for (i,j),z in d.items())>=sum(d.values())-1e-10 for s in product([-1,1],repeat=N)),2**N)
