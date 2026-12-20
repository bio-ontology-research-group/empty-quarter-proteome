import csv,gzip,collections,random,math
from pathlib import Path
from Bio import SeqIO
from statistics import mean
B=Path('../../../analysis')
P=B/'literature/novelty/parallel'
def read(f):return csv.DictReader(open(f),delimiter='\t')
seq={r.id:str(r.seq).rstrip('*') for path in (B/'revision/order/raw/local.faa',P/'holdout.faa') for r in SeqIO.parse(path,'fasta')}
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[4] for r in read(B/'sorting_draft/inputs/taxonomy_r232.tsv')}
flag=set(open(B/'revision/flags/mag_exclusion_union.txt').read().split())
def hits(s):return [i+1 for i,c in enumerate(s[:40]) if i>=3 and c=='C' and s[i-1] in 'GAS' and s[i-2] in 'ASTVI' and s[i-3] in 'LVI']
l=collections.defaultdict(dict)
for r in csv.DictReader(gzip.open(B/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 if r['focal_family'].endswith(('360159_21','360159_20')):l[r['genome'],r['contig'],r['focal_index']][int(r['offset'])]=r
pairs={};extra=set()
for k,w in l.items():
 x=w[0];j=1 if x['strand']=='+' else -1
 def cog(i):return i in w and w[i]['strand']==x['strand'] and w[i]['eggnog_og']=='COG3544'
 if x['family'].endswith('360159_21'):
  if -j in w and cog(j):pairs[x['gene'],w[j]['gene']]=w[-j]['family'].endswith('360159_20') and w[-j]['strand']==x['strand']
 else:
  for a,b in [(j,2*j),(-2*j,-j)]:
   if cog(a) and cog(b) and not w[a]['family'].endswith('360159_21'):extra.add((w[a]['gene'],w[b]['gene']))
def check(f,p):
 d={(r['center'],r['downID']):r for r in read(f)}
 assert set(d)==set(p)
 for (a,b),r in d.items():
  assert tax[a.split('::')[0]]==r['tax']
  for s,key in [(a,'upos'),(b,'vpos')]:assert ','.join(map(str,hits(seq[s])))==r[key]
  if f=='local.tsv':assert str(p[a,b])==r['pair']
 print(f,len(p),sum(bool(hits(seq[a])) for a,b in p),sum(bool(hits(seq[b])) for a,b in p))
check('local.tsv',pairs);check('challenge.tsv',extra)
panel={}
for a,b in sorted(pairs):
 g=a.split('::')[0]
 if g not in flag:panel.setdefault(tax[g],b)
assert set(panel.values())=={r['downID'] for r in read('local.tsv') if r['panel']=='True'}
n=len(panel);x=sum(bool(hits(seq[b])) for b in panel.values());z=1.959964
print(x,n,[(x+z*z/2+i*z*math.sqrt(x*(1-x/n)+z*z/4))/(n+z*z) for i in [-1,1]])
random.seed(223)
def perm(s):
 s=list(s[:40]);idx=[i for i in range(1,40) if s[i]!='C'];a=[s[i] for i in idx]
 for _ in range(5000):
  random.shuffle(a)
  for i,t in zip(idx,a):s[i]=t
  yield bool(hits(s))
print('shuffle',mean(y for b in panel.values() for y in perm(seq[b])))
print('positions',collections.Counter(i for a,b in pairs for i in hits(seq[b])))
print('contexts',collections.Counter((v,bool(hits(seq[b]))) for (a,b),v in pairs.items()))
print('motifs',[sum(any(s[i]=='M' and s[i+3:i+5]=='HH' for i in range(len(s)-4)) for pair in pairs for s in [seq[pair[k]]]) for k in (0,1)])
ref=iter(Path('../P116/ref.fa').read_text().splitlines())
c=collections.Counter()
for h,s,t in zip(ref,ref,ref):
 _,g,k,_=h.split('|')
 if g!='NEGATIVE' or k not in ['LIPO','SP','NO_SP']:continue
 assert len(s)>=40 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
 c[k]+=1
 if k=='LIPO':c['boundary']+=any(t[i-2:i]=='LO' for i in hits(s))
 else:c[k,'hits']+=bool(hits(s))
print(c)
