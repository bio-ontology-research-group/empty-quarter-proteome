from collections import Counter,defaultdict
from itertools import combinations
import gzip,sys,math
from pathlib import Path
from Bio import Phylo,__version__
print(sys.version,'Bio',__version__)
def valid(pairs):
 return any(len({g for g,f in triple})==3 and len({f for g,f in triple})==2 for triple in combinations(pairs,3))
assert not valid(enumerate('aaa')) and not valid(enumerate('abc')) and valid(enumerate('aab'))
assert not valid([(1,'a'),(2,'a'),(1,'b')])
for p in (.5,.8):print(p,sum(math.comb(20,k)*p**k*(1-p)**(20-k) for k in range(15,21)))
base=Path('../../../../analysis/sorting_draft/inputs')
tax={r.split('\t')[0]:r.strip().split('\t')[-1].split(';') for r in open(base/'taxonomy_r232.tsv')}
tips=[x.name for x in Phylo.read(base/'bac120.tree','newick').get_terminals()]
assert len(set(tips))==len(tips)
tips=set(tips)
genes={}
for r in gzip.open('../../P058/window.gz','rt'):
 a=r.rstrip('\n').split('\t')
 key=(a[0],a[1],int(a[2]))
 assert key not in genes
 genes[key]=a
focus=[k for k,a in genes.items() if a[7]=='V45PRr1__self_SemiBin_488::V45PRr1_161295_16']
copies=Counter(g for g,c,i in focus)
names=Counter(tax[g][6] for g in copies)
strict=defaultdict(list)
upper=defaultdict(list)
for g,c,i in focus:
 a=genes[g,c,i]
 b=genes.get((g,c,i+(1 if a[5]=='+' else -1)))
 if not b or b[5]!=a[5] or b[14]!='Usp':continue
 assert b[7] not in ('','-')
 o,s=tax[g][3],tax[g][6]
 upper[o].append((g,b[7]))
 if copies[g]!=1 or g not in tips or o=='o__' or (s!='s__' and names[s]>1):continue
 if a[11]!='COG0659' or a[14]!='STAS,Sulfate_transp' or not all((g,c,j) in genes for j in range(i-2,i+3)):continue
 strict[o].append((g,b[7]))
print(len(focus),len(copies))
for label,d in [('primary',strict),('relaxed',upper)]:
 print(label,'hits genomes families orders >=3 mixed',sum(map(len,d.values())),len({g for p in d.values() for g,f in p}),len({f for p in d.values() for g,f in p}),len(d),sum(len(set(g for g,f in p))>=3 for p in d.values()),sum(valid(p) for p in d.values()))
 with open(label+'.tsv','w') as w:
  for o,p in sorted(d.items()):
   print(o,len(set(g for g,f in p)),len(set(f for g,f in p)),int(valid(p)),sep='\t',file=w)
assert sum(valid(p) for p in strict.values())<20
