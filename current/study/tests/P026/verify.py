import csv,gzip
from collections import defaultdict,Counter
from pathlib import Path
D=Path('../../../analysis/sorting_draft')
co={r['genome']:r for r in csv.DictReader(open('review/cohort.tsv'),delimiter='\t') if r['quality']=='True'}
idx={}; hits=defaultdict(list)
for l in open('dom'):
 if l.startswith('#'):continue
 a=l.split()
 if int(a[16])-int(a[15])+1>=189:idx[a[0]]=1
for l in gzip.open('panel.gz','rt'):
 if l.startswith('>') and 'partial=00' in l:
  g=l.split()[0][1:];m,seq=g.split('::')
  if m not in co or g not in idx:continue
  t=co[m];c,i=seq.rsplit('_',1)
  dist=(int(i)-int(t['focal_index']))*(1 if t['strand']=='+' else -1) if c==t['contig'] else None
  if dist!=None and t['type']=='alternative':print(g,t['focal_index'],dist,t['genus'])
  hits[m].append(dist)
alt=[m for m in co if co[m]['type']=='alternative']
std=set(co)-set(alt)
assert all(2 in hits[m] for m in std)
assert all(x==None or abs(x)>5 for m in alt for x in hits[m])
far=[m for m in alt if any(x!=None for x in hits[m])]
assert {co[m]['genus'] for m in far}=={'Steroidobacter'}
assert all(len(hits[m])>1 for m in far)
print(Counter(len(hits[m]) for m in alt))
print(len(alt),sum(bool(hits[m]) for m in alt),len(far),len(std),sum(len(hits[m])>1 for m in std),file=open('numbers','w'))
