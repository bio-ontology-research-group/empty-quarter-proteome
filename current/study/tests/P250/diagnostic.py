import gzip,re,statistics as st
from math import comb
from collections import defaultdict,Counter
rows=[x.split() for x in open('pairs.tsv')]
assert len(set(x[0] for x in rows))>=12 and len(set(x[1] for x in rows))>=6
ids={x.split()[0] for x in open("masked.tsv") if x.split()[2]=="new" and x.split()[6]=="1"}
p={}
with gzip.open('../P045/members.gz','rt') as h:
 for l in h:
  s=next(h).strip()
  g=l[1:].split()[0]
  if g in ids:
   p[g]=''.join(re.search('C..C.{11}(.).{5}C..C(.)',s).groups())
print(Counter(p.values()))
