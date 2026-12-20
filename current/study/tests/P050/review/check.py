from pathlib import Path
import gzip,csv,collections
base=Path('../analysis/sorting_draft')
orders={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(base/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
groups=collections.defaultdict(list)
with gzip.open(base/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['focal_family']=='30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3':
   groups[r['genome'],r['contig'],int(r['focal_index'])].append(r)
counts=collections.Counter()
bygroup=collections.defaultdict(set)
for (g,c,i),rows in groups.items():
 rows.sort(key=lambda r:int(r['start']))
 k=[int(r['index']) for r in rows]
 assert k==list(range(min(k),max(k)+1))
 x=rows[k.index(i)]
 assert x['eggnog_og']=='COG3795'
 if x['strand']=='-': rows.reverse()
 seq=rows[rows.index(x)+1:]
 hits=[j for j,y in enumerate(seq,1) if y['eggnog_og']=='COG4941' and y['strand']==x['strand'] and j<=4]
 typ='paired' if 1 in hits else ('other' if seq else 'missing')
 counts[typ,orders[g]]+=1
 bygroup[typ].add(g)
 if typ!='paired':print(g,i,x['strand'],hits,[(y['eggnog_og'],y['strand'],y['product']) for y in seq])
print(counts, len(groups),len(set.union(*bygroup.values())))
for t,v in bygroup.items(): print(t,len(v),len(set(map(orders.get,v))))
print('overlap',bygroup['paired']&bygroup['other'], bygroup['paired']&bygroup['missing'])
