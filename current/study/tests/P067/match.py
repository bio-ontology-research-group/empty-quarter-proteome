import gzip,sys,platform
from collections import defaultdict,Counter
print(platform.python_version())
families=open('ids').read().split()
genes=set(open('seq/ids').read().split())
tax={x[0]:x[3].split(';')[3] for x in (l.rstrip().split('\t') for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')) if x[0]!='genome'}
def rows():
 with gzip.open('loci/bins.gz','rt') as f:
  for l in f:yield l.rstrip('\n').split('\t')
def key(r,d=0):return (r[0],r[1],int(r[2])+d)
p={r[6]:r for r in rows() if r[7] in families}
assert set(p)==genes
need={key(r,d) for r in p.values() for d in (-1,0,1)}
w={}
for r in rows():
 k=key(r)
 if k in need:
  assert k not in w
  w[k]=r
seq={};gc={}
for l in gzip.open('seq/members.gz','rt'):
 if l.startswith('>'):
  name=l.split()[0][1:]
  assert name not in seq
  seq[name]=''
  if 'partial=00' in l:gc[name]=float(l.split('gc_cont=')[1])
 else:seq[name]+=l.strip().rstrip('*')
print('records',len(p),len(seq),len(gc))
assert set(seq)==genes
by=defaultdict(lambda:[[],[]])
for i,r in p.items():
 if r[12:15]!=['V','ko:K18138','ACR_tran'] or i not in gc or not 900<=len(seq[i])<=1200 or not all(key(r,d) in w for d in (-1,1)):continue
 assert int(r[4])-int(r[3])+1==3*(len(seq[i])+1)
 by[r[0]][int(r[7]!=families[0])].append(i)
def match(a,b):
 return abs(len(seq[b])-len(seq[a]))*20<=len(seq[a]) and abs(gc[b]-gc[a])<=.03000001
pairs=[]
for g,(aa,bb) in sorted(by.items()):
 for a in aa:
  for b in bb:
   if tax[g]!='o__' and match(a,b):pairs.append((tax[g],g,a,b))
orders=sorted(set(x[0] for x in pairs))
n=len(set(x[1] for x in pairs))
print('pairs genomes orders',len(pairs),n,len(orders))
with open('matched.tsv','w') as f:
 for x in pairs:print(*x,sep='\t',file=f)
if n<30 or len(orders)<10:sys.exit('stop')
