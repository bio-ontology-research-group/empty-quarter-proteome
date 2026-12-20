from analyze import *
out.flush()
from collections import Counter
import ast
counts=Counter()
for r in csv.DictReader(open('sites.tsv'),delimiter='\t'):
 if int(r['pick']):
  s=seq[r['id']]
  h=ast.literal_eval(r['hmm'])
  for mask,f in enumerate([ref,ref[:117]+'XX'+ref[119:]]):
   opts=a.align(f,s)
   assert len(opts)<10000
   coords={tuple(int(x.indices[1,i]) if i>=0 else -1 for i in x.inverse_indices[0][117:119]) for x in opts}
   counts[mask,r['motif'],len(coords),h in coords]+=1
   print(r['order'],mask,len(opts),coords,h)
print(counts)
data=list(csv.DictReader(open('sites.tsv'),delimiter='\t'))
p=[r for r in data if int(r['pick'])]
def total(group):return sum(int(r['confirmed']) for r in p if r['group']==str(group))
assert total(0)==total(1)==7
with open('counts.tex','w') as f:
 for name,n in dict(orders=len(p),plain=sum(int(r['plainHit']) for r in p),first=total(0)+total(1),half=total(0),stable=sum(counts[1,m,1,True] for m in ['DI','DV']),variant=counts[1,'NV',1,True],ties=counts[1,'DV',2,True],shift=counts[1,'DV',1,False]).items():
  print(r'\newcommand{\fas'+name+'}{'+str(n)+'}',file=f)
