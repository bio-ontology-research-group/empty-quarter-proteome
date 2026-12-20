import gzip,csv
F='V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
rows={}
with gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as h:
 for r in csv.DictReader(h,delimiter='\t',quoting=3):
  if r['focal_family']==F:
   k=r['genome'],r['contig'],int(r['focal_index'])
   rows.setdefault(k,{})[int(r['offset'])]=r
matches={}
for k,v in rows.items():
 s=v[0]['strand']
 n=v.get(1 if s=='+' else -1)
 matches[v[0]['gene']]=(int(bool(n) and n['pfam']=='Usp'),int(bool(n) and n['pfam']=='Usp' and n['strand']==s))
print(len(rows),len(matches),list(map(sum,zip(*matches.values()))))
import os
if os.path.exists('copies.tsv'):
 with open('copies.tsv') as h:
  assert matches=={r['gene']:(int(r['anystrand']),int(r['hit'])) for r in csv.DictReader(h,delimiter='\t') if r['f']=='True'}
 print('all gene identities and flags agree')
