import csv,collections,statistics as st,gzip
hits=collections.defaultdict(list)
for s in open('replay.dom'):
 if not s.startswith('#'):
  a=s.split()
  hits[a[3]].append((int(a[17]),int(a[16])-int(a[15])+1))
w={r[6]:r for r in csv.reader(gzip.open('../P058/window.gz','rt'),delimiter='\t',quoting=csv.QUOTE_NONE)}
assert set(open('genomes').read().split()).isdisjoint(open('../P093/genomes').read().split())
orders=collections.defaultdict(list)
fam=collections.defaultdict(list)
for r in csv.DictReader(open('results.tsv'),delimiter='\t'):
 k=r['target']
 g=w[k]
 i=int(g[2])-(1 if g[5]=='+' else -1)
 a=w[k.rsplit('_',1)[0]+'_'+str(i)]
 assert a[7]=='V45PRr1__self_SemiBin_488::V45PRr1_161295_16' and a[5]==g[5] and r['control'] not in w
 ds=[]
 for c in ('target','control'):
  x,y=sorted(hits[r[c]])
  ds.append(x[1]-y[1])
  assert ds[-1]==int(r[c+'Span'])
 orders[r['order']].append(ds)
 fam[g[7]].append(ds[0]-ds[1])
m=lambda i:st.mean(st.mean(p[i] for p in v) for v in orders.values())
print(len(orders),len(fam),m(0),m(1),m(0)-m(1),st.mean(map(st.mean,fam.values())))
