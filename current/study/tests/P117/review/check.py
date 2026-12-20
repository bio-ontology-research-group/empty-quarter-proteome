from pathlib import Path
import gzip,csv,re,collections
root=Path(__file__).resolve().parents[4]/'analysis/sorting_draft'
orders={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in csv.DictReader(open(root/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
groups=collections.defaultdict(dict)
with gzip.open(root/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for row in f:
  if row.startswith('38Sr1__self_SemiBin_45::38Sr1_431454_16\t'):
   r=row.split('\t')
   g=groups[tuple(r[1:4])]
   i=int(r[4])
   assert i not in g
   g[i]=r
duf={k:v for k,v in groups.items() if 'DUF1003' in v[0][16].split(',')}
complete={k:v for k,v in duf.items() if set(range(-4,5))<=v.keys()}
print('total, DUF, complete',len(groups),len(duf),len(complete))
for primary in [True,False]:
 for offsets in [(-2,-1,1,2),(-4,-3,3,4)]:
  counts=collections.defaultdict(list)
  for k,g in complete.items():
   e,t=set(),set()
   for i in offsets:
    r=g[i]
    p=r[12].lower()
    d=r[16].split(',')
    if 'Epimerase' in d and (not primary or ('epimerase' in p and re.search('udp-|cdp-|gdp-|dtdp-',p))):e.add(r[9])
    if any(x.startswith(('Glyco_trans','Glycos_trans')) for x in d) and (not primary or (re.search('glycosyl[ -]?transferase',p) and 'like' not in p and 'domain' not in p)):t.add(r[9])
   if not primary and e and t and abs(offsets[0])==2: print(orders[k[0]],g[0][9],[(i,g[i][12],g[i][16]) for i in offsets if g[i][9] in e|t])
   for name,hit in zip(['all','E','T','joint','same gene'],[True,e,t,e and t and len(e|t)>1,e&t]):
    if hit:counts[name].append(orders[k[0]])
  print('primary' if primary else 'diagnostic',offsets)
  for name in ['all','E','T','joint','same gene']:
   v=counts[name]
   print(name,len(v),len(set(v)-{''}),v.count(''))
  print(collections.Counter(counts['joint']))
