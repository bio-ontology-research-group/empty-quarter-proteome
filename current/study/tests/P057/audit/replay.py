# From project root, python3 tests/P057/audit/replay.py
import csv,gzip
from collections import defaultdict, Counter
from pathlib import Path
from statistics import median
d=Path('tests/P056')
r=Path('../analysis')
def labels(s):return frozenset(s.split(','))
def tail(length,end):return length-end
assert labels('DUF4212')!=labels('DUF421') and tail(110,90)==tail(150,130)
f={a:b for a,b,*_ in csv.reader(open(r/'submission/files/SupplementaryData3.tsv'),delimiter='\t') if b in ('M67','M70')}
order={a:v.split(';')[3] for a,_,_,v in csv.reader(open(r/'sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t') if a!='genome'}
members={}
for l in gzip.open(d/'members.gz','rt'):
 if l.startswith('>'):
  name=l.split()[0][1:]
  if len(l.split())==1: group=name
  else: gene=name;complete='partial=00;' in l
 elif group in f:
  assert gene not in members
  members[gene]=(group,complete,len(l.strip()))
hits=defaultdict(dict)
for l in open(d/'hmmscan.tbl'):
 if l.startswith('#'):continue
 a=l.split();g=a[3]
 if g in members and (int(a[16])-int(a[15])+1)*2>=int(a[2]):
  assert int(a[5])==members[g][2] and a[0] not in hits[g]
  hits[g][a[0]]=tuple(map(int,a[17:19]))
seen=set();rows=defaultdict(list);counts=Counter()
for x in csv.DictReader(gzip.open(r/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 if x['offset']!='0' or x['focal_family'] not in f:continue
 g=x['gene'];b=x['genome'];m=f[x['focal_family']]
 assert g not in seen and x['focal_family']==members[g][0] and g.startswith(b+'::')
 seen.add(g);lab=labels(x['pfam'])
 h=hits[g];ok=members[g][1] and len(h)==2 and h['YetF_N'][1]<h['YetF_C'][0]
 counts[m,x['pfam'],ok]+=1
 if ok and 'DUF421' in lab:
  case=lab==labels('DUF421,DUF1657')
  assert case or lab==labels('DUF421')
  rows[m,order[b],case,b].append(tail(members[g][2],h['YetF_C'][1]))
assert seen==members.keys()
print(counts)
for M in sorted(f.values()):
 C={(o,b):v for (m,o,t,b),v in rows.items() if m==M and t}
 print(M,len(C),'mixed bins',len(set(o for o,b in C)),'orders')
 matched=0
 for O in sorted(set(o for o,b in C)):
  cases=[v for (o,b),w in C.items() if o==O for v in w]
  controls=[w for (m,o,t,b),w in rows.items() if m==M and o==O and not t and (o,b) not in C]
  vals=sum(controls,[])
  print(O,sorted(cases),len(controls),'control bins',len(vals),'chains', (min(vals),median(vals),max(vals),sorted(set(cases)&set(vals))) if vals else '-')
  matched+=int(bool(vals) and O!='o__')
 print('matched',matched)
