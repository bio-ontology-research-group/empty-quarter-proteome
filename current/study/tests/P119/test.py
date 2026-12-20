import csv,re,sys,Bio,scipy
from Bio import SeqIO
from Bio.Align import substitution_matrices
from scipy.stats import binomtest
from collections import Counter
import numpy as np
print(sys.version,Bio.__version__,scipy.__version__,np.__version__)
seq={r.id:str(r.seq) for r in SeqIO.parse('input.fa','fasta')}
family={l.split()[1] for l in open('../P008/map.tsv') if '38Sr1_431454_16' in l.split()[0]}
rep=next(x for x in family if '38Sr1_431454_16' in x)
def hits(p):
 return {a[0]:list(map(int,a[15:21])) if a[10]=='1' else None for a in map(str.split,open(p+'.dom')) if a[0]!='#'}
du,b=hits('PF06210'),hits('PF00027')
order={}
for row in csv.reader(open('../P118/proteins.tsv'),delimiter='\t'):
 m=re.search(r'([^,]+) \(order\)',row[1])
 if m:order[row[0]]=m[1].strip()
tax={l.split()[0]:l.rstrip().split('\t')[-1].split(';')[3][3:] for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv') if not l.startswith('genome\t')}
for x in family:order[x]=tax.get(x.split('::')[0],'')
aa='ACDEFGHIKLMNPQRSTVWY'
def valid(w):return len(w)==39 and set(w)<=set(aa)
def pos(x):return du[x][4]-1
def flank(x):return seq[x][pos(x)-44:pos(x)-5]
def core(x):return seq[x][pos(x):pos(x)+80]
def select(ids,train=False):
 d={}
 for x in sorted(ids):
  if not order.get(x) or not du.get(x) or du[x][0]>5 or du[x][1]<95:continue
  if train:
   if not b.get(x) or pos(x)-b[x][5]<44:continue
  elif x in b:continue
  if pos(x)>=44 and valid(flank(x)) and len(core(x))==80:d.setdefault(order[x],x)
 return sorted(d.values())
train=select([r.id for r in SeqIO.parse('../P118/seq.fa','fasta') if r.id in b],True)
print('train',train)
mat=substitution_matrices.load('BLOSUM62')
def score(w,ref):
 return sum(mat[i,j] for x in ref for i,j in zip(w,x))/len(ref)
toy=aa+aa[:-1]
assert score(toy,[toy])>score(toy[::-1],[toy])
ref=list(map(flank,train))
controls=sorted(x for x in seq if '::' in x and x not in family|du.keys()|b.keys())
def match(x,pool):
 k=pos(x)
 w=flank(x)
 a=Counter(w)
 opts=[]
 for y in pool:
  if 5*abs(len(seq[y])-len(seq[x]))>len(seq[x]):continue
  v=seq[y][k-44:k-5]
  if valid(v):opts.append((78-2*sum((a&Counter(v)).values()),y,v))
 if not opts:return
 dist,y,v=min(opts)
 return [order[x],x,y,k,dist,w,v,score(w,ref),score(w[::-1],ref),score(v,ref)]
def panel(ids,label):
 pool=set(controls)
 kept=train.copy()
 rows=[]
 eligible=select(ids)
 for x in eligible:
  if any(sum(i==j for i,j in zip(core(x),core(y)))>=56 for y in kept):continue
  kept.append(x)
  r=match(x,pool)
  if r:
   pool.remove(r[2])
   rows.append(r)
 with open(label+'.tsv','w') as f:csv.writer(f,delimiter='\t').writerows(rows)
 n=len(rows)
 wins=sum(r[-3]>max(r[-2:]) for r in rows)
 print(label,len(ids),len(eligible),len(kept)-len(train),n,wins)
 if not n:return False
 p=binomtest(wins,n,.5,alternative='greater').pvalue
 print(p,binomtest(wins,n).proportion_ci(method='wilson'),np.median([r[-3:] for r in rows],axis=0))
 return n>=20 and wins/n>=.75 and p<.025
if panel([r.id for r in SeqIO.parse('external.fa','fasta')],'external'):
 print('local pass',panel(family,'western'))
 print('rep',match(rep,controls))
