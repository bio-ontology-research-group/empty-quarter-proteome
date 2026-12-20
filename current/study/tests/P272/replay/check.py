import csv, gzip, math, sys, Bio
from collections import defaultdict, Counter
from statistics import mean
from functools import cache
from Bio import SeqIO, pairwise2
from Bio.Align import substitution_matrices
print(Bio.__version__,sys.version)
alphabet="ACDEFGHIKLMNPQRSTVWY"
B=dict(substitution_matrices.load("BLOSUM62"))
@cache
def selfscore(s): return sum(B[a,a] for a in s)
def align(x,y):return pairwise2.align.globalds(x,y,B,-11,-1,score_only=True)/math.sqrt(selfscore(x)*selfscore(y))
def baseline(x,y):return -math.sqrt(math.log(len(x)/len(y))**2+sum((x.count(a)/len(x)-y.count(a)/len(y))**2 for a in alphabet))
def choices(x,refs,criterion):
 s=[criterion(x,y) for y in refs]
 return {k for k,v in enumerate(s) if v==max(s)}
def rate(a,b):return len(a&b)/(len(a)*len(b))
def calc(rows):
 obs=mean(rate(a,b) for a,b in rows)
 null=mean(rate(a,b) for a,_ in rows for _,b in rows)
 return obs,null,obs-null
assert calc([({0},{1}),({1},{0})])==(0,.5,-.5)
assert calc([({0},{1}),({0},{0})])==(.5,.5,0)
refs={}
for feat in SeqIO.read('../ref','embl').features:
 if feat.type=='CDS':
  name=feat.qualifiers.get('locus_tag',[''])[0]
  if name in ['SVEN_'+k for k in ['0747','0748','4376','4377','7130','7131']]:refs[name[-4:]]=feat.qualifiers['translation'][0]
print({k:len(v) for k,v in refs.items()})
L=[[refs[k] for k in keys] for keys in [('0748','4376','7130'),('0747','4377','7131')]]
def read(path):return csv.DictReader(open(path),delimiter='\t')
copies={r['gene_n']:r for r in read('../../P052/copies.tsv') if r['hit']=='1.0'}
groups=defaultdict(list)
orders={}
wanted=set()
for r in read('../../P053/targets'):
 c=copies[r['gene_n']]
 assert c['g']==r['g'] and c['f']==r['f']
 groups[c['g']].append(c)
 orders[c['g']]=r['order']
 wanted.update([c['gene'],c['gene_n']])
assert len(wanted)==432
seq={}
for path in ['../corrected/members.gz','../../P053/members.gz']:
 for record in SeqIO.parse(gzip.open(path,'rt'),'fasta'):
  if record.id in wanted and len(record.seq):
   s=str(record.seq).removesuffix('*')
   if set(s)<=set(alphabet) and 'partial=00' in record.description:
    assert record.id not in seq
    seq[record.id]=s
print('unusable',len(wanted-set(seq)))
def score(c):
 x=[seq.get(c[k],'') for k in ['gene','gene_n']]
 if len(x[1])<300 or not all(.5*len(y)<=len(s)<=2*len(y) for s,refs in zip(x,L) for y in refs):return None
 p=[[choices(s,refs,f) for s,refs in zip(x,L)] for f in [align,baseline]]
 if max(map(len,p[0]))>1:return None
 return p
keep={}
variable=Counter()
for i,(g,cs) in enumerate(groups.items()):
 p=list(map(score,cs))
 if i==0:print('pilot',g,p,flush=True)
 if None in p:continue
 keep[g]=p
 if all(len(set(next(iter(j[0][k])) for j in p))>=2 for k in [0,1]):variable[orders[g]]+=1
print('eligible',len(keep),sum(map(len,keep.values())),Counter(orders[g] for g in keep),'variable',variable)
if sum(variable.values())<15 or len(variable)<4:sys.exit('eligibility fails')
for subset in [False,True]:
 totals=defaultdict(list)
 for g,p in keep.items():
  if subset:
   fam={}
   for c,row in sorted(zip(groups[g],p),key=lambda t:t[0]['gene']):
    if c['f']=='False':fam.setdefault(c['family'],row)
   p=list(fam.values())
   if len(p)<2:continue
  totals[orders[g]].append(tuple(v for rows in zip(*p) for v in calc(rows)))
 vals=[]
 for o,t in totals.items():
  vals.append(tuple(map(mean,zip(*t))))
  print(subset,o,len(t),vals[-1])
 print('overall',tuple(map(mean,zip(*vals))))
 print('leave one',[mean(v[2] for j,v in enumerate(vals) if i!=j) for i in range(len(vals))])
