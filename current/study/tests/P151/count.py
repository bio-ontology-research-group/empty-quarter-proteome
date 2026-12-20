import csv,gzip,platform
from collections import defaultdict
def groups(rows,shared=False,exclude=False):
 orig={(i,c,d) for i,c,d,p,a in rows if a=='original'}
 g=defaultdict(dict)
 for i,c,d,p,a in rows:
  if a!='same_batch' or shared and (i,c,d) not in orig:continue
  s=tuple(sorted(set(p.split(','))-{'','NA','-'}))
  if not s or exclude and 'TonB_dep_Rec' in s:continue
  prev=g[c,s].setdefault(i,d)
  assert d in '+-' and prev==d
 return {k:v for k,v in g.items() if len(v)>1}
a=[(i,'C',d,p,'same_batch') for i,d,p in [('a','+','X,Y'),('a','+','X,Y'),('b','-','Y,X'),('c','+','Z'),('d','+','Z')]]
assert list(groups(a).values())==[{'a':'+','b':'-'},{'c':'+','d':'+'}]
assert not groups(a+[('b','C','+','Y,X','original'),('a','C','+','X,Y','original')],True)
print(platform.python_version(),'pilot passed')
rows=[tuple(r[k] for k in 'family variable direction pfam analysis'.split()) for r in csv.DictReader(gzip.open('../analysis/revision/biology/results/all_marker_calls.tsv.gz','rt'),delimiter='\t')]
assert sum(a=='same_batch' for *_,a in rows)==571
print('shared exclude contrast repeated mixed triplets')
with open('tests/P151/groups.tsv','w') as f:
 for shared in (False,True):
  for exc in (False,True):
   g=groups(rows,shared,exc)
   for c in sorted({r[1] for r in rows}):
    v=[x for (k,s),x in g.items() if k==c]
    m=[x for x in v if len(set(x.values()))>1]
    print(shared,exc,c,len(v),len(m),sum(len(x)>2 for x in m))
   if not exc:
    for (c,s),x in sorted(g.items()):
     print(int(shared),c,','.join(s),len(x),len(set(x.values())),*sorted(d+i for i,d in x.items()),sep='\t',file=f)
