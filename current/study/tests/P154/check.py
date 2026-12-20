from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import csv
rows={r['gene']:r for r in csv.DictReader(open('calls.tsv'),delimiter='\t')}
for r in SeqIO.parse('../P019/raw.fa','fasta'):
 if 'partial=00' not in r.description:assert r.id not in rows;continue
 s=str(r.seq).rstrip('*')
 v=max(ProteinAnalysis(s[i:i+19]).gravy() for i in range(len(s)-18))
 assert round(v*190)==int(rows.pop(r.id)['peak190'])
 if v>=1.6:print(r.id,v)
assert not rows
