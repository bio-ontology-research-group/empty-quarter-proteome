import csv,gzip,sys,collections
print(sys.version)
def tab(p):
 return csv.DictReader(open(p),delimiter='\t')
def possible(n,f):return n>1 or f>0
assert possible(1,1) and possible(2,0) and not possible(1,0)
co={r['genome']:r['order'] for r in tab('../P087/results.tsv') if r['treS'] not in ['missing','multiple']}
hit={r['genome']:r['family'] for r in tab('../P086/windows.tsv') if r['genome'] in co and 0<abs(int(r['offset']))<=2 and r['ko']=='ko:K05343'}
assert len(hit)==len(co)==53
print(next(iter(hit.items())))
def read(x):
 return gzip.open('../../../analysis/sorting_draft/inputs/og_'+x+'.tsv.gz','rt')
k={r['og'] for r in csv.DictReader(read('annot'),delimiter='\t') if r['ko']=='ko:K05343'}
sp={a:set(c.strip().split(',')) for a,b,c in (l.split('\t') for l in read('by_species')) if a in k}
n={r['og']:int(r['n_prot']) for r in csv.DictReader(read('composition'),delimiter='\t') if r['og'] in k}
print(len(k),len(sp),len(n),len(set(hit.values())-k))
with open('pairs.tsv','w') as f:
 for g,a in hit.items():
  gs=[b for b in sp if g in sp[b]]
  assert a in gs and n[a]>=len(sp[a])
  print(g,co[g],a,len(gs),n[a]-len(sp[a]),possible(len(gs),n[a]-len(sp[a])),sep='\t',file=f)
