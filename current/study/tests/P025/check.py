import gzip,csv,collections as C
path='../analysis/sorting_draft/results/loci_three_families_genes.tsv.gz'
loci=C.defaultdict(dict)
for x in csv.DictReader(gzip.open(path,'rt'),delimiter='\t'):
 if x['focal_family'].startswith('45PRr2_'):
  loci[x['genome'],x['contig'],int(x['focal_index'])][int(x['index'])]=x
counts=C.Counter();gen=C.defaultdict(set)
for (m,c,i),g in loci.items():
 s=g[i]['strand'];d={'-':-1,'+':1}[s]
 def pf(j):
  x=g.get(i+j*d)
  return None if not x else x['pfam'] if x['strand']==s else 'opposite'
 left=pf(-1)=='PepSY_TM_like_2'
 u=pf(1)=='DUF4198'
 q=u and left and pf(2)=='ApbE'
 counts[q,u,pf(1) if not u else 'label']+=1
 gen[m].add((u,q))
 if left and pf(1)=='ApbE':
  for j in [-1,0,1]:
   x=g[i+j*d]; print(x['gene'],x['start'],x['end'],x['strand'],x['pfam'])
print(counts,len(gen),C.Counter(tuple(sorted(x)) for x in gen.values()))
assert len(loci)==208 and counts[True,True,'label']==100
n=sum(v for (q,u,p),v in counts.items() if u)
assert n==sum(r['middle']=='DUF4198' and r['domains'].split('|')[2]=='DUF4198' for r in csv.DictReader(open('tests/P025/calls.tsv'),delimiter='\t'))
assert counts[False,False,'ApbE']==1
z=loci['V17PRr1__single_SemiBin_130','V17PRr1_1215154',443]
assert z[440]['pfam']=='DUF4198' and z[440]['strand']==z[443]['strand']=='+'
print('same strand downstream',n,'of',len(loci))
open('tests/P025/numbers.txt','w').write(f'{n} {len(loci)} {counts[True,True,"label"]}\n')
