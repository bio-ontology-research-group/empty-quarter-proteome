import csv,collections as c,sys,statistics as st
print(sys.version)
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
H={x.split()[2] for x in open('../P219/upstream.tsv')}
assert len(H)==10
p='TPP_enzyme_C,TPP_enzyme_M,TPP_enzyme_N'
def test(w):
 t=1 if w[0]['strand']=='+' else -1
 if not {-t,-2*t,t}<=w.keys():return
 return tuple(int(w[i]['strand']==w[0]['strand'] and w[i]['pfam']==p) for i in [-t,-2*t])+(int(w[-t]['family'] in H),)
for t,s,z in [(1,'+','-'),(-1,'-','+')]:
 assert test({0:dict(strand=s),-t:dict(strand=s,pfam=p,family='x'),-2*t:dict(strand=z,pfam=p),t:{}})==(1,0,0)
W=c.defaultdict(dict);F=set()
for x in csv.DictReader(open('../P210/loci'),delimiter='\t'):
 g=x['genome']
 if x['focal_family'].endswith('::F27Dr1_263647_7'):F.add(g)
 if x['focal_family'].endswith('::F33PRr1_1456961_16'):W[g,x['contig'],x['focal_index']][int(x['offset'])]=x
counts=c.Counter(g for g,i,j in W if g not in F)
print(len(counts),sum(v==1 for v in counts.values()))
O=c.defaultdict(list)
with open('calls.tsv','w') as f:
 for (g,i,j),w in W.items():
  if counts[g]!=1 or len(T[g])<=3 or test(w)==None:continue
  O[T[g]].append(test(w))
  print(g,T[g],w[0]['gene'],*test(w),sep='\t',file=f)
a=sum(O.values(),[])
print(len(a),len(O))
assert len(a)>=40 and len(O)>=10
print([sum(t) for t in zip(*a)])
print([st.mean(t) for t in zip(*a)])
print([st.mean(t) for t in zip(*[[st.mean(v) for v in zip(*b)] for b in O.values()])])
print(min(st.mean(u-v for o,b in O.items() if o!=i for u,v,h in b) for i in O))
