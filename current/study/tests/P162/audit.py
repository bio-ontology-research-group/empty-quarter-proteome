from Bio import SeqIO
from collections import Counter,defaultdict
import csv
rows=list(csv.DictReader(open('coverage.tsv'),delimiter='\t'))
a=list(SeqIO.parse('all.afa','fasta'))
assert len(a)==777 and str(a[0].seq).replace('-','')==str(a[-1].seq).replace('-','')
cols=[i for i,c in enumerate(a[0].seq) if c!='-']
counts=Counter()
f=defaultdict(Counter)
for r,s in zip(rows,a[1:]):
 v=r['span']
 if v:
  assert int(v)==len(str(s.seq[cols[84]+1:cols[115]]).replace('-',''))
 counts[v]+=1
 f[r['order'],r['family']][v]+=1
print(counts)
bound=Counter()
for (o,g),c in f.items():bound[o]+=min(c['30'],c['38'])
print(bound.most_common(3),sum(bound.values()),sum(v>0 for v in bound.values()))
for k in ('30','38','40','37','39',''):
 print(k,len({r['order'] for r in rows if r['span']==k}))
assert len({r['mag'] for r in rows})==775
alt={i['gene']:i for i in csv.DictReader(open('check/spans.tsv'),delimiter='\t')}
assert len(alt)==len(rows)
for r in rows:
 t=alt[r['gene']]
 assert (t['order'],t['family'],t['stable'])==(r['order'],r['family'],r['span'])
assert rows[0]['span']=='38'
print('All primary and independent calls agree')
