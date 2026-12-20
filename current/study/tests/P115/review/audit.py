from pathlib import Path
from statistics import mean
from collections import Counter,defaultdict
import csv,gzip,subprocess
here=Path(__file__).resolve().parent
tests=here.parents[1]
src=tests.parents[1]/'analysis/sorting_draft'
def table(f): return csv.DictReader(f,delimiter='\t')
def readseq(path):
 for line in gzip.open(path,'rt'):
  if line.startswith('>'):
   header=line[1:].strip().split(' # ')
   if len(header)==1: family=header[0]
  else:
   gene,a,b,strand,attrs=header
   seq=line.strip().removesuffix('*')
   assert int(b)-int(a)+1 in [3*len(seq),3*len(seq)+3]
   yield family,gene,seq,'partial=00' in attrs and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
m=(tests/'P027/ids').read_text().split()[0]
tax={r['genome']:r for r in table(open(src/'inputs/taxonomy_r232.tsv'))}
focal=[(j,s,c) for f,j,s,c in readseq(tests/'P027/members.gz') if f==m]
genome=lambda j:j.split('::')[0]
copies=Counter(genome(j) for j,s,c in focal)
cases={}
for j,s,c in focal:
 t=tax[genome(j)]
 if copies[genome(j)]==1 and c and s.count('C')==2 and float(t['checkm_completeness'])>=90 and float(t['contamination'])<=5:
  cases[j]=t['canonical_gtdb_r232_classification'].split(';')[3][3:]
windows=defaultdict(dict)
for r in table(gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 if r['focal_family']==m:
  windows[r['genome'],r['contig'],int(r['focal_index'])][int(r['index'])]=r
pairs={}
loss=Counter()
for (_,_,i),w in windows.items():
 x=w[i]
 j=x['gene']
 if j not in cases:continue
 y=w.get(i+(1 if x['strand']=='+' else -1))
 if not y:loss['absent']+=1
 elif y['strand']!=x['strand']:loss['opposite '+y['pfam']]+=1
 elif y['pfam']!='SPW':loss[y['pfam']]+=1
 else:
  gap=max(int(x['start']),int(y['start']))-min(int(x['end']),int(y['end']))-1
  pairs[y['gene']]=(j,cases[j],y['family'],gap)
print(len(cases),len(pairs),loss)
seqs={j:s for f,j,s,c in readseq(tests/'P028/members.gz') if j in pairs and c and 90<=len(s)<=160}
assert seqs.keys()==pairs.keys()
spans=Counter()
with open(here/'input.fa','w') as f:
 for j,s in sorted(seqs.items()):print('>'+j,s,'>decoy'+j,s[::-1],sep='\n',file=f)
subprocess.run(['hmmsearch','--cut_ga','--domtblout',here/'hits',tests/'P028/model',here/'input.fa'],stdout=subprocess.DEVNULL,check=True)
for line in open(here/'hits'):
 if line.startswith('#'):continue
 a=line.split()
 spans[a[0]]=max(spans[a[0]],int(a[16])-int(a[15])+1)
print('Excluded spans',Counter(spans[j] for j in pairs if spans[j]<70),'reverse max',max(spans['decoy'+j] for j in pairs))
cs={j:s.count('C') for j,s in seqs.items() if spans[j]>=70>spans['decoy'+j]}
for k,subset in [(1,cs),(2,cs),(1,[j for j in cs if pairs[j][3]>=0])]:
 d=defaultdict(list)
 for j in subset:d[pairs[j][k]].append(cs[j]>=2)
 rates=list(map(mean,d.values()))
 loo=[(sum(rates)-r)/(len(rates)-1) for r in rates]
 print(len(set(map(genome,subset))),Counter(cs[j] for j in subset),len(d),mean(rates),min(loo),max(loo))
actual={r['gene']:(r['short'],r['order'],r['family'],int(r['gap']),int(r['span']),int(r['reverse']),int(r['length']),r['c']) for r in table(open(here.parent/'rows.tsv'))}
assert actual=={j:(*p,spans[j],spans['decoy'+j],len(seqs[j]),str(cs.get(j,'NA'))) for j,p in pairs.items()}
print('All rows match')
