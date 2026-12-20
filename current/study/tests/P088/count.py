import gzip,csv,collections,sys
print(sys.version)
def tab(p):
 return csv.DictReader(open(p),delimiter='\t')
co={r['genome']:r['order'] for r in tab('../P087/results.tsv') if r['treS'] not in ['missing','multiple']}
hit={r['genome']:r['gene'] for r in tab('../P086/windows.tsv') if r['genome'] in co and 0<abs(int(r['offset']))<=2 and r['ko']=='ko:K05343'}
assert len(hit)==len(co)==53
def other(d,h):
 assert h in d
 return sorted(d-{h})
assert other({'x'},'x')==[] and other({'x','y'},'x')==['y']
genes=collections.defaultdict(dict)
for line in gzip.open('bins.gz','rt'):
 g,c,i,id,f,k=line.split()
 assert id not in genes[g]
 genes[g][id]=k
assert genes.keys()==co.keys()
for r in tab('../P086/windows.tsv'):
 if r['genome'] in co:assert genes[r['genome']][r['gene']]==r['ko']
orders=collections.Counter()
with open('pairs.tsv','w') as out:
 for g,h in hit.items():
  far=other({id for id,k in genes[g].items() if k=='ko:K05343'},h)
  if far: orders[co[g]]+=1
  print(g,co[g],len(genes[g]),h,len(far),','.join(far),sep='\t',file=out)
print(sum(map(len,genes.values())),sum(orders.values()),len(orders),orders)
