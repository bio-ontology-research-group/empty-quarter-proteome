import gzip,csv,collections as c
def rows(p):return list(csv.reader(gzip.open(p,'rt'),delimiter='\t',quoting=csv.QUOTE_NONE))
w=rows('../P058/window.gz')
u=rows('calls.gz')
assert len(set(a[6] for a in u))==len(u)
hits={a[6]:a for a in w}
assert all(hits[a[6]]==a for a in u if a[6] in hits)
M=[a for a in w if a[7]=='V45PRr1__self_SemiBin_488::V45PRr1_161295_16']
copies=c.Counter(a[0] for a in M)
single=c.Counter((a[0],a[7]) for a in u)
ban=set(open('../P094/genomes').read().split())
tax={a[0]:a[-1].split(';')[3] for a in list(csv.reader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
def at(a,d):return hits.get(a[6].rsplit('_',1)[0]+'_'+str(int(a[2])+d))
targets=[]
for a in M:
 g=a[0]
 if g in ban or tax[g]=='o__':continue
 b=at(a,1 if a[5]=='+' else -1)
 if b and b[5]==a[5] and b[14]=='Usp':
  assert b in u
  targets.append((g,b[7],copies[g]==1 and a[11]=='COG0659' and a[14]=='STAS,Sulfate_transp' and all(at(a,i) for i in [-2,-1,1,2])))
print(len(M),len(targets),len(ban))
for name in ['primary','expanded']:
 edges=c.Counter((tax[g],k) for g,k,t in targets if single[g,k]==1 and (t or name=='expanded'))
 opts=c.defaultdict(set)
 table=list(csv.DictReader(open(name+'.tsv'),delimiter='\t'))
 assert len(table)==len(edges)
 for row in table:
  o,k=row['order'],row['family']
  assert edges[o,k]==int(row['targets'])
  gs={g for (g,f),n in single.items() if f==k and n==1 and g not in ban and tax.get(g)==o and not any(g==a and f==b for a,b,_ in targets)}
  assert sorted(gs)==row['ids'].split(',') if gs else not row['ids']
  if gs:opts[o].add(k)
 # exhaustive sets reachable using each order at most once
 reach={frozenset()}
 for ks in opts.values():
  reach|={s|{k} for s in reach for k in ks}
 print(name,sum(edges.values()),len(edges),len(opts),len(set.union(*opts.values())),max(map(len,reach)))
