import csv,gzip,math,sys
from pathlib import Path
from collections import Counter
def components(d):
 out=[]
 for k,s in d.items():
  g={k}
  for a in out.copy():
   if any(s & d[i] for i in a):
    g.update(a);out.remove(a)
  out.append(g)
 return sorted(map(sorted,out))
assert components(dict(a={1},b={2},c={1,2},d={3}))==[['a','b','c'],['d']]
print(sys.version,'toy passed')
base=Path('../analysis')
p=base/'sorting_draft/inputs'
def read(f):return csv.DictReader(open(f),delimiter='\t')
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in read(p/'taxonomy_r232.tsv')}
U=set(T)-set((p/'excluded_genomes.txt').read_text().split())
M={r['family'] for r in read(base/'revision/biology/results/figure3d_source_rows.tsv') if r['analysis']=='original' and r['cog']=='N' and r['habitat']=='root-adjacent'}
A={r[0] for r in csv.reader(gzip.open(p/'og_annot.tsv.gz','rt'),delimiter='\t',quoting=csv.QUOTE_NONE) if r[4]=='ko:K02392'}
G={r[0]:set(r[2].split(','))&U for r in csv.reader(gzip.open(p/'og_by_species.tsv.gz','rt'),delimiter='\t') if r[0] in A|M}
B=set.union(*(G[k] for k in M))
O=sorted(G.keys()-M)
assert (len(U),len(M),len(A),len(O))==(5437,18,82,33)
def finite(v):
 try:return math.isfinite(float(v))
 except ValueError:return False
F={r['family']:all(finite(r[c]) for c in ('screen_t','tree_t','t')) for r in csv.DictReader(gzip.open(base/'revision/batch/results/robust_full_RD.tsv.gz','rt'),delimiter='\t') if r['family'] in O}
D={}
with open('tests/P074/audit.tsv','w') as f:
 print('family','species','shared','orders','largest','row','complete',sep='\t',file=f)
 for k in O:
  s=G[k];c=Counter(T[i] for i in s);D[k]=set(c)
  print(k,len(s),len(s&B),len(c),max(c.values()),int(k in F),int(F.get(k,False)),sep='\t',file=f)
for test in [lambda k:True,lambda k:len(G[k])>=20,lambda k:len(G[k])>=20 and F.get(k),lambda k:len(G[k])>=20 and not B&G[k],lambda k:len(G[k])>=20 and not B&G[k] and F.get(k)]:
 d={k:D[k] for k in O if test(k)}
 print(len(d),len(components(d)),list(map(len,components(d))))
print('missing',len(A-G.keys()),'rows',len(F),'complete',sum(F.values()))
def best(pool):
 if not pool:return 0
 k,*others=pool
 return max(best(others),1+best([j for j in others if not D[k]&D[j]]))
print('order-disjoint ceiling',best([k for k in O if len(G[k])>=20]))
