import csv,statistics,re,sys
sys.path.insert(0,'tests/P027/review')
from independent import prim,gs,groups
x,y=prim
assert all(re.search('C..C',s) for s in x.values())
assert all(len(x[g])<.75*len(y[g]) for g in gs)
spans=list(csv.DictReader(open('tests/P027/span.tsv'),delimiter='\t'))
assert len(spans)==len(gs) and {r['genome'] for r in spans}==gs
inside=[]
for r in spans:
 if float(r['coverage'])>=.8 and float(r['identity'])>=.3 and float(r['score'])>float(r['rev']):
  s=y[r['genome']];i,j=int(r['left']),int(r['tail'])
  assert min(i,j)>50
  inside.append((s.count('C'),s[i:len(s)-j].count('C')))
A=[s for g,s,c in groups[0] if c]
assert min(b for a,b in inside)==0 and max(b for a,b in inside)==3
nums=dict(short=len(x),few=sum(s.count('C')<4 for s in x.values()),long=len(y),shortlen=statistics.median(map(len,x.values())),longlen=statistics.median(map(len,y.values())),allshort=len(A),allfew=sum(s.count('C')<4 for s in A),both=len(gs),aligned=len(inside),whole=sum(a>=4 for a,b in inside))
print(nums)
with open('tests/P027/vkcounts.tex','w') as f:
 for k,v in nums.items(): print(r'\expandafter\def\csname Result@vk'+k+r'\endcsname{' + format(v,'g') +'}',file=f)
