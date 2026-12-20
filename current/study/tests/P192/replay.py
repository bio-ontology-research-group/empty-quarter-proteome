from Bio import SeqIO
from collections import Counter
import csv,statistics as st
a=list(SeqIO.parse('out.fa','fasta'))
ix=[i for i,c in enumerate(a[0].seq) if c!='-']
rows={r['gene']:r for r in csv.DictReader(open('results.tsv'),delimiter='\t') if r['used']=='1'}
m=Counter(''.join(str(r.seq[ix[k]]) for k in (7,8)) for r in a[1:] if r.id in rows)
print(m)
assert sum(m.values())==74 and all(k[0]=='S' for k in m) and m['SS']+m['ST']==12 and m['SR']+m['SK']==46
for s in (slice(2),slice(2,None)):
 vals={}
 for i,r in rows.items():
  g=i.split('::')[0]
  t=r['residues'][s].replace('-','')
  vals.setdefault(r['order'],{}).setdefault(g,[]).append(st.mean(c in 'ST' for c in t))
 print(len(vals),sum(map(len,vals.values())),st.mean(st.mean(st.mean(x) for x in d.values()) for d in vals.values()))
