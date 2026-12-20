from collections import defaultdict, Counter
from csv import DictReader
from statistics import mean
tax={x['genome']: x['canonical_gtdb_r232_classification'].split(';')[3] for x in DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
loc={}; fam=defaultdict(list)
for r in DictReader(open('../../P210/loci'),delimiter='\t'):
 k=r['genome'],r['contig'],int(r['index'])
 v=r['family'],r['strand'],frozenset(r['pfam'].split(','))
 assert loc.setdefault(k,v)==v
for k,v in loc.items():
 if v[0].endswith('::F33PRr1_1456961_16'):fam[k[0],'R'].append(k)
 if v[0].endswith('::F27Dr1_263647_7'):fam[k[0],'F'].append(k)
D=frozenset('TPP_enzyme_C,TPP_enzyme_M,TPP_enzyme_N'.split(','))
def check(x,s):return bool(x and x[1:]==(s,D))
assert check(('', '+',D),'+') and check(('','-',D),'-') and not check(('', '+',D),'-')
P=[];H=[]
for (g,f),K in list(fam.items()):
 if f!='R':continue
 F=fam[g,'F']
 for k in K:
  _,c,i=k;s=loc[k][1];d=1 if s=='+' else -1
  up,prev,post=[loc.get((g,c,i+d*n)) for n in [-1,-2,1]]
  if (g,c,i+d) in F and post[1]==s:
   P.append((g, len(F)==len(K)==1,check(up,s),up[0] if up else None))
  if len(K)==1 and not F and len(tax[g])>3 and up and prev and post:
   H.append((g,tax[g],int(check(up,s)),int(check(prev,s)),up[0],s==up[1]))
A={z for g,a,b,z in P if b}
print('found ordered and matched genomes, families',len(set(g for g,*_ in P)),len(set(g for g,a,b,z in P if b)),len(A))
print('single total and matched',sum(a for g,a,b,z in P),sum(a*b for g,a,b,z in P))
assert not set(g for g,*_ in P)&set(g for g,*_ in H)
O={x[1] for x in H}
def stats(rows):
 return (mean(x[2] for x in rows),mean(x[2]-x[3] for x in rows))
print('held out, orders, first, second',len(H),len(O),sum(x[2] for x in H),sum(x[3] for x in H))
print('genome',stats(H),'order',list(map(mean,zip(*(stats([x for x in H if x[1]==o]) for o in O)))))
print('min leave one order out', min(stats([x for x in H if x[1]!=o])[1] for o in O))
if stats(H)[0]<0.5 or stats(H)[1]<0.3:print('first flank from ten families (any, same strand)',sum(x[4] in A for x in H),sum(x[4] in A and x[5] for x in H))
with open('held.tsv','w') as f:
 for x in sorted(H):print(*x,sep='\t',file=f)
print('min leave one order out (equal weights)',min(mean(stats([x for x in H if x[1]==o])[1] for o in O-{j}) for j in O))
