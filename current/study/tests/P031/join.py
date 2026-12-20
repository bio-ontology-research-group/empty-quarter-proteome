import csv,gzip,collections,sys,Bio
from Bio import SeqIO
from pathlib import Path
p=Path('../../../analysis/sorting_draft')
print(sys.version,Bio.__version__)
a=open('ids_all').read().strip()
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(p/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
seq=SeqIO.to_dict(SeqIO.parse('real.fa','fasta'))
hits=collections.defaultdict(list)
for l in open('hits.tsv'):
 if l.startswith('#'):continue
 x=l.split()
 assert x[4]=='PF07485.18'
 hits[x[0]].append((int(x[17]),int(x[18])))
assert set(hits)==set(seq) and all(len(v)==2 and v[0][1]<v[1][0] for v in hits.values())
with gzip.open(p/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 rows=[r for r in csv.DictReader(f,delimiter='\t') if r['focal_family']==a and r['offset']=='0']
assert len(rows)==len(seq)==51 and set(seq)=={r['gene'] for r in rows}
c=collections.Counter()
with open('calls.tsv','w') as f:
 print('gene','genome','order','complete','len','DUF','M23','product',sep='\t',file=f)
 for r in rows:
  g=r['gene'];s=seq[g];t=tax[r['genome']]
  assert list(map(int,s.description.split(' # ')[1:3]))==[int(r['start']),int(r['end'])]
  ok='partial=00' in s.description and not set(str(s.seq))-set('ACDEFGHIKLMNPQRSTVWY')
  c[ok,'M23' in r['product']]+=1
  print(g,r['genome'],t,ok,len(s),hits[g],0,r['product'],sep='\t',file=f)
print(c,hits[a])
