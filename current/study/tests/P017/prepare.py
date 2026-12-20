from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from pathlib import Path
p=Path('../../literature/P016')
m=MMCIF2Dict(str(p/'model.cif'))
gb,rs=[SeqIO.read(p/'ortiz'/f,'genbank') for f in ('ref.gb','refseq.gb')]
u=[str(r.seq) for r in SeqIO.parse(p/'ortiz/locus.faa','fasta')]
with open('pilot.fa','w') as f,open('prefix.fa','w') as q:
 for k,n in zip('ABCDE',[87,88,90,93,96]):
  c,=[x for x in gb.features if x.qualifiers.get('protein_id')==[f'SMB946{n}.1']]
  r,=[x for x in rs.features if x.type=='CDS' and x.location==c.location]
  s=str(c.extract(gb.seq).translate(table=11,cds=True))
  assert s==c.qualifiers['translation'][0]==r.qualifiers['translation'][0] and s in u
  a={int(i):seq1(t) for i,t,b in zip(*[m['_atom_site.'+j] for j in ('label_seq_id','label_comp_id','label_asym_id')]) if b==k}
  z=''.join(a[i] for i in range(1,len(a)+1))
  assert s.startswith(z)
  print(k,c.qualifiers['protein_id'][0],len(s),len(z),[i+1 for i,t in enumerate(s) if t=='C'],s[len(z):])
  print('>'+k,s,sep='\n',file=f)
  print('>'+k,s[:80],'>rev'+k,s[:80][::-1],sep='\n',file=q)
