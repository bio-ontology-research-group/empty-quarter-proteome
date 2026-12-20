from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import json,sys,Bio
print(sys.version,Bio.__version__)
root='../../literature/'
seq=MMCIF2Dict(root+'P188/2D1P.cif')['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n','')
assert seq[12:140]==str(next(SeqIO.parse(root+'P189/native.fa','fasta')).seq)
for r in SeqIO.parse('control.afa','fasta'):
 s=str(r.seq)
 i=[j for j,c in enumerate(s) if c.isupper() or c=='-'][76]
 print(r.id,s[i],sum(c.isalpha() for c in s[:i+1]))
hits=[]
for f in ('expanded','full'):
 d=json.load(open(root+'P189/'+f+'.json'))
 rows=d['resultList']['result']
 assert len(rows)==d['hitCount']
 hits.extend((x['source'],x['id']) for x in rows)
print(len(set(hits)),'distinct records')
