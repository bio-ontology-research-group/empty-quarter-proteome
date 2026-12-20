from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from collections import Counter
import csv,gzip,re
p='../../P042/'
aln={s.id:str(s.seq) for s in SeqIO.parse(p+'joint.aln','fasta')}
for name,nums in [('5HA8',(107,111)),('1NF9',(151,155))]:
 r=[x for x in PDBParser(QUIET=True).get_structure('',p+name+'.pdb')[0]['A'] if x.id[0]==' ']
 assert ''.join(seq1(x.resname) for x in r)==aln[name].replace('-','')
 cols=[j for j,x in zip([j for j,c in enumerate(aln[name]) if c!='-'],r) if x.id[1] in nums]
 print(name,cols,aln[name][cols[0]:cols[1]+1])
 if name=='5HA8':ref=cols
 assert ref==cols
with gzip.open(p+'members.gz','rt') as f:raw={s.id:str(s.seq).rstrip('*') for s in SeqIO.parse(f,'fasta') if s.seq and 'partial=00' in s.description}
rows=[x for x in csv.DictReader(open(p+'calls.tsv'),delimiter='\t') if x['complete']=='1' and x['rev']=='0']
best={}
for x in sorted(rows,key=lambda x:(-float(x['quality']),x['id'])):
 if x['order']:best.setdefault(x['order'],x['id'])
assert set(best.values())=={x['id'] for x in rows if x['pick']=='1'}
for group in [best.values(),[x['id'] for x in rows]]:
 c=Counter()
 for i in group:
  s=aln[i]
  assert raw[i]==s.replace('-','')
  a,b=[len(s[:j].replace('-','')) for j in cols]
  assert b-a==4
  c[raw[i][a]+raw[i][b]]+=1
 print(len(group),c, [sum(bool(re.search('Q...C',raw[i][::step])) for i in group) for step in (1,-1)])
