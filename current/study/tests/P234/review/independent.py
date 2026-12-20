import gzip,csv,collections,networkx as nx
from fractions import Fraction
def tab(name):
 with open('../../P233/'+name+'.tsv') as f: yield from csv.DictReader(f,delimiter='\t')
focal='58Sr1__single_SemiBin_123::58Sr1_980504_63'
bins={u['bin']:u for u in tab('eligible')}
recur={u['bin'] for u in tab('queries') if u['yes']=='True'}
calls={}
with gzip.open('../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for g in csv.DictReader(f,delimiter='\t'):
  if g['focal_family']==focal and g['genome'] in bins:
   k=g['genome'],g['contig'],int(g['index'])
   value=(g['gene'],g['family'],int(g['start']),int(g['end']))
   assert calls.setdefault(k,value)==value
index={v[0]:k for k,v in calls.items()}
def flanks(b):
 seen=set(); pair=[]
 for h in 'ab':
  n,c,i=index[bins[b][h]]
  assert n==b and calls[n,c,i][1]==focal
  window=[calls.get((b,c,i+j)) for j in range(-2,3)]
  if None in window:return
  for a in window:
   if a[0] in seen:return
   seen.add(a[0])
  assert sorted(a[2] for a in window)==[a[2] for a in window]
  x,y=window[1][1],window[3][1]
  if '::' not in x or '::' not in y or focal in (x,y): print('excluded',x,y);return
  pair.append((x,y))
 return pair
def score(A,B):
 m=[len(set(a)&set(b)) for a in A for b in B]
 return int(m[0]>0)+int(m[3]>0),int(m[1]>0)+int(m[2]>0),any(sorted(a)==sorted(b) for a in A for b in B)
A=[('x','z'),('y','w')]
assert score(A,A)[0:2]==(2,0) and score(A,A[::-1])[0:2]==(0,2)
assert score(A,A[:1]*2)[:2]==(1,1)
ok={b:flanks(b) for b in bins}
print('ok',sum(bool(a) for a in ok.values()))
for restrict in [True,False]:
 stats=collections.Counter();orders=collections.defaultdict(set);G=nx.Graph()
 for p in tab('pairs'):
  q,r=p['query'],p['ref']
  if restrict and q not in recur:continue
  if p['hit']!='True':continue
  o=p['order']
  orders[q,'all'].add(o)
  a,b=ok[q],ok[r]
  if not (a and b):
   orders[q,'upper'].add(o);stats['missing']+=1;continue
  orders[q,'avail'].add(o)
  if Fraction(p['ab'])>Fraction(p['aa']): b=b[::-1]
  if not sum(v for k,v in stats.items() if k!='missing'):print('pilot',q,r,a,b)
  x,y,block=score(a,b);stats[x,y,block]+=1
  if x:orders[q,'any'].add(o)
  if x==2 and y==0:
   print("dual",q,r,a,b)
   orders[q,'dual'].add(o);orders[q,'upper'].add(o)
  if x!=y and not block:G.add_edge(bins[q]['order'],o)
 print('recurrent only',restrict,stats,G.edges,len(nx.max_weight_matching(G,maxcardinality=True)))
 if restrict:
  print('query all avail any dual upper')
  for q in sorted(recur):print(q,*[len(orders[q,key]) for key in ['all','avail','any','dual','upper']])
