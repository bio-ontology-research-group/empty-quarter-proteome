import csv,gzip
from collections import defaultdict, Counter
base='../../../analysis/'
ids={r['family']:('M' if r['cooc_group']=='M116' else 'R' if 'MR_MLE' in r['pfam'] else 'F') for r in csv.DictReader(open(base+'submission/files/SupplementaryData3.tsv'),delimiter='\t') if r['cooc_group'] in ('M116','M12')}
assert len(ids)==3
genes={}
for r in csv.DictReader(gzip.open(base+'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 key=r['genome'],r['contig'],int(r['index'])
 val=ids.get(r['family'],'x'),r['strand']
 assert genes.setdefault(key,val)==val
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(base+'sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
pairs=[];missing=set();hits=set();opp=set()
for (g,c,i),v in genes.items():
 if v[0]!='R':continue
 s=v[1];d=1 if s=='+' else -1
 if genes.get((g,c,i+d))!=('F',s):continue
 pairs.append(g)
 for j in [i-d,i+2*d]:
  if (g,c,j) not in genes:missing.add(g)
  elif genes[g,c,j][0]=='M':
   if genes[g,c,j][1]==s:
    assert j==i+2*d
    hits.add(g)
   else:opp.add(g)
print(len(pairs),len(set(pairs)),len(missing),len(hits),len(opp),len(hits|missing),Counter(T[g] for g in hits))
for key,S in [('missing',missing),('hit',hits),('reverse',opp),('pair',set(pairs))]:
 assert S=={x[1] for x in csv.reader(open('calls.tsv'),delimiter='\t') if x[0]==key}
