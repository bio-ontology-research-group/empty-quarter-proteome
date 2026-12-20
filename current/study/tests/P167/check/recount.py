from Bio import SeqIO
from collections import Counter
import gzip, csv
a={r.id:str(r.seq) for r in SeqIO.parse('../../P066/ind.aln','fasta')}
raw={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(gzip.open('../../P066/members.gz','rt'),'fasta') if 'partial=00;' in r.description}
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
idx=[j for j,c in enumerate(a['structure']) if c!='-']
cols=[idx[p-1] for p in (265,269,333)]
def call(i):return ''.join(a[i][j] for j in cols)
assert call('structure')=='ERR'
s={}
ph={}
with open('mafft.tsv','w') as f:
 for i in sorted(raw):
  assert raw[i]==a[i].replace('-','')
  ph[i],o=tax[i.split('::')[0]][1::2][:2]
  s.setdefault(o,i)
  print(i,int(s[o]==i),call(i),*[len(a[i][:j+1].replace('-','')) for j in cols],sep='\t',file=f)
for i in set(a)-set(raw):print(i,call(i))
for group in [raw,s.values()]:
 print(len(group), [Counter(call(i)[j] for i in group) for j in range(3)])
for p in sorted(set(ph.values())):
 ids=[i for i in s.values() if ph[i]!=p]
 print(p,len(ids),sum((call(i)[2]=='R')-0.5*((call(i)[1]=='R')+(call(i)[0]=='E')) for i in ids)/len(ids))
