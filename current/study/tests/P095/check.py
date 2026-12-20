from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import Bio,sys
print(sys.version,Bio.__version__)
for k in ['1JMV','3AB7']:
 p='../../literature/P093/'+k
 s=str(next(SeqIO.parse(p+'.fa','fasta')).seq)
 assert s==str(SeqIO.to_dict(SeqIO.parse('pilot.fa','fasta'))[k].seq)
 d=MMCIF2Dict(p+'.cif')
 r={int(i) for a,c,i,o in zip(*(d['_atom_site.'+x] for x in ['label_asym_id','label_atom_id','label_seq_id','occupancy'])) if a=='A' and c=='CA' and float(o)>0}
 print(k,len(s),len(r),sorted(set(range(1,len(s)+1))-r),len(r.intersection(range(153,269))))
