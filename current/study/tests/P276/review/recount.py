from pathlib import Path
from collections import defaultdict, Counter
import csv,gzip,sys
base=Path('../analysis/sorting_draft')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3:6] for r in csv.DictReader(open(base/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
a,b='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34','T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
genes=defaultdict(dict)
edges={a:set(),b:set()}
with gzip.open(base/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for line in f:
  if not line.startswith((a+'\t',b+'\t')):continue
  t,g,c,i,o,j,_,_,_,gene,h=line.split('\t',11)[:11]
  if o=='0':
   assert i==j and h==t and gene not in genes[g,t]
   genes[g,t][gene]=(c,int(i))
  if t!=h and h in edges and abs(int(o))<=4:
   edges[t].add((g,c,int(i if t==a else j),int(j if t==a else i)))
def paired(x,y):
 return [(c,i,j) for c,i in x for d,j in y if d==c and 1<=abs(i-j)<=4]
assert paired([('c',1)],[('c',5),('c',6),('d',2)])==[('c',1,5)]
print(sys.version)
for t in (a,b): print(t,sum(len(v) for (g,k),v in genes.items() if k==t),sum(k==t for g,k in genes))
both={g for g,k in genes if (g,a) in genes and (g,b) in genes}
pairs={(g,*p) for g in both for p in paired(genes[g,a].values(),genes[g,b].values())}
assert pairs==edges[a]==edges[b]
linked={g for g,*_ in pairs}
single={g for g in linked if len(genes[g,a])==len(genes[g,b])==1}
print(len(both),len(pairs),len(linked),len(single))
for g in sorted(linked): print(g,*tax[g],len(genes[g,a]),len(genes[g,b]))
for group in [linked,single]:
 for k in (0,1):print(Counter(tax[g][k] for g in group))
 for o in sorted({tax[g][0] for g in group}):
  print(o,Counter(tax[g][2] for g in group if tax[g][0]==o))
