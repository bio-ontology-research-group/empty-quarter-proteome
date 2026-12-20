import csv,gzip,collections
g=collections.defaultdict(list)
with gzip.open('../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['focal_family'].endswith('::30PRr3_1046076_3'):
   g[r['genome'],r['contig'],r['focal_index']].append(r)
C=collections.Counter()
for key,L in g.items():
 x,=[r for r in L if r['index']==key[-1]]
 L.sort(key=lambda r:int(r['start']),reverse=x['strand']=='-')
 i=L.index(x)
 def match(y):return x['strand']==y['strand'] and y['eggnog_og']=='COG4941'
 if i and match(L[i-1]):
  print('reverse',key,L[i-1]['family'],L[i-1]['pfam'],L[i-1]['end'],x['start'])
  C['reverse']+=1
 if i+1==len(L):C['unknown']+=1
 else:
  y=L[i+1]
  C['pair' if match(y) else 'opposite' if y['strand']!=x['strand'] else 'unassigned' if y['eggnog_og']=='-' else 'different']+=1
print(C)
assert C==dict(reverse=1,pair=39,unknown=2,opposite=5,unassigned=3,different=3)
