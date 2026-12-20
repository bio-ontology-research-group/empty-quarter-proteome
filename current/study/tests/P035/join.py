from Bio import SeqIO
from collections import Counter
import csv
h={l.split()[0] for l in open('hits') if not l.startswith('#')}
s=SeqIO.to_dict(SeqIO.parse('real.fa','fasta'))
assert h<=s.keys()
rows=list(csv.reader(open('windows'),delimiter='\t'))
for k in sorted({r[0] for r in rows}):
 a=[r for r in rows if r[0]==k]
 assert all(len(s[r[9]])*3 in [int(r[7])-int(r[6])+1,int(r[7])-int(r[6])-2] for r in a)
 print(k,len(a),len(set(r[1] for r in a)),Counter(('DUF892' in r[12],r[9] in h,'partial=00' in s[r[9]].description) for r in a))
 print(Counter((r[10],r[12],r[9] in h) for r in a if r[9] in h or 'DUF892' in r[12] or r[4]=='0'))
 print('genomes with hit',len({r[1] for r in a if r[9] in h}))
