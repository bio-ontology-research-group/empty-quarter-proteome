import gzip, hashlib, csv
from collections import Counter
from pathlib import Path
tests=Path(__file__).resolve().parents[2]
src=tests.parent.parent/'analysis'
masked=tests/'P250/masked.tsv'
assert hashlib.sha256(masked.read_bytes()).hexdigest()=='ce9b1cbf10033e72fd8523be3a959b3250fa1089bd55b700f9b1513966718229'
excluded=set((src/'revision/flags/mag_exclusion_union.txt').read_text().split())
tax={r['genome']:r for r in csv.DictReader(open(src/'sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
def rank(b,i):
 return tax[b]['canonical_gtdb_r232_classification'].split(';')[i][3:]
def quality(b):
 return float(tax[b]['checkm_completeness'])>=90 and float(tax[b]['contamination'])<=5
rows=[x.split() for x in masked.read_text().splitlines()]
assert len({r[0] for r in rows})==len(rows)
old={r[0] for r in rows if r[2]=='old'}
new={r[0] for r in rows if r[2]=='new' and r[6]=='1'}
assert len(old)==34 and len(new)==51 and not any(int(r[7]) for r in rows)
focal=dict(line.split()[::-1] for line in (tests/'P045/ids').read_text().splitlines())
def binof(g):return g.split('::')[0]
assert all(binof(g)==b for g,b in focal.items())
assert not (old|new)&focal.keys()
assert {binof(g) for g in old|new}<=set(focal.values())
seq={}
with gzip.open(tests/'P045/members.gz','rt') as f:
 for h in f:
  s=next(f).strip()
  g=h[1:].split()[0]
  if g in old|new:
   assert 'partial=00' in h and 110<=len(s)<=190
   seq[g]=s
def contig(g):return g.rsplit('_',1)[0]
def report(gs):
 bins={binof(g) for g in gs}
 orders=Counter(rank(b,3) for b in bins)
 print(len(gs),len({seq[g] for g in gs}),len(bins),len({b.split('__')[0] for b in bins}),len(orders),orders)
 return bins
for stage in range(3):
 print('stage',stage,'genes unique_sequences bins prefixes orders')
 groups=[]
 for gs in (old,new):
  keep={g for g in gs if not stage or (binof(g) not in excluded and rank(binof(g),3) and (stage==1 or quality(binof(g))))}
  groups.append(report(keep))
 a,b=groups
 shared=a&b
 print('shared',shared)
 if stage==1:
  for i in [3,1]:
   x,y=({rank(k,i) for k in group} for group in groups)
   print(i,len(x),len(y),x&y)
 if stage==2:
  strict={binof(g) for g in old for h in new if binof(g)==binof(h) and binof(g) in shared and contig(g)!=contig(h)}
  print('strict',strict)
  counts=Counter(rank(k,3) for k in strict)
  print('order range and leave-one-order-out range', min(counts.values(),default=0),max(counts.values(),default=0),len(strict)-max(counts.values(),default=0),len(strict)-min(counts.values(),default=0))
  print(counts)
  print('strict prefixes',Counter(k.split('__')[0] for k in strict))
  valid={(g,h) for g in old for h in new if binof(g)==binof(h) and binof(g) in strict and contig(g)!=contig(h)}
  print('valid pairs',len(valid))
  for i in [0,1]:
   report({p[i] for p in valid})
  print('unique sequences across both groups',len({seq[g] for p in valid for g in p}))
  print('focal also in masked subset',len(strict & {binof(r[0]) for r in rows if r[2]=='focal'}))
calls={r['genome'] for r in csv.DictReader(open(tests/'P045/calls.tsv'),delimiter='\t') if r['m10']=='True'}
assert {binof(g) for g in old|new} <= calls
