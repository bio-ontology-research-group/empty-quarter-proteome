from pathlib import Path
import gzip,csv,sys
from collections import defaultdict
root=Path('../analysis/sorting_draft/inputs')
def read(p):return csv.DictReader(open(p),delimiter='\t')
def calc(groups,a,b):
 out=[]
 for t,s in groups.items():
  n,x,y=len(s),len(s&a),len(s&b)
  if x*y:out.append((t,n,x,y,len(s&a&b),x*y/n,x<n and y<n))
 return out
assert calc({'a':set('abcd')},set('ab'),set('bc'))==[('a',4,2,2,1,1,True)]
assert not calc({'a':{'a'},'b':{'b'}},{'a'},{'b'})
print(sys.version)
T={r['genome']:r for r in read(root/'taxonomy_r232.tsv')}
U=T.keys()-set((root/'excluded_genomes.txt').read_text().split())
assert len(U)==5437
ids=['F31Dr2__self_SemiBin_169::F31Dr2_574798_2',open('tests/P027/ids').readline().strip()]
M={}
for l in gzip.open(root/'og_by_species.tsv.gz','rt'):
 k,_,s=l.rstrip('\n').split('\t')
 if k in ids:
  assert k not in M
  M[k]=set(s.split(','))
a,b=map(M.get,ids)
A={r['gene'].split('::')[0] for r in read('tests/P259/rows.tsv')}
B={r['g'] for r in read('tests/P027/calls.tsv') if r['f']=='M14'}
print('matrix, calls, discrepancies',len(a),len(b),len(A),len(B),a^A,b^B)
assert a==A and b==B and a|b<=T.keys()
assert a- {min(a)} != A
for label,S in [('all',U),('strict',{g for g in U if float(T[g]['checkm_completeness'])>=90 and float(T[g]['contamination'])<5})]:
 for d in (0,4,5,6):
  D=defaultdict(set)
  for g in S:
   t=tuple(T[g]['canonical_gtdb_r232_classification'].split(';')[:d])
   if not d or len(t[-1])>3:D[t].add(g)
  u=set.union(*D.values())
  R=calc(D,a,b)
  V=[r for r in R if r[-1]]
  print(label,d,'n a b both',len(u),len(u&a),len(u&b),len(u&a&b),'shared expected',len(R),sum(r[5] for r in R),'variable orders expected',len(V),len({r[0][:4] for r in V}),sum(r[5] for r in V))
  if d==6:
   for r in sorted(R):print(*r)
   print('deletions',sorted({(sum(r[4] for r in R if r[0][:4]!=o),sum(r[5] for r in R if r[0][:4]!=o)) for o in {t[:4] for t in D}}))
