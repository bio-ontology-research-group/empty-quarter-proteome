from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
for c in PDBParser(QUIET=True).get_structure('x','ref.pdb')[0]:
 lig=next(r for r in c if r.resname=='6CS')
 for r in c:
  if r.id[0]!=' ':continue
  d=min([a-b for a in r if a.name not in ('N','CA','C','O') for b in lig]+[99])
  if d<=4:print(c.id,r.id[1],seq1(r.resname),round(d,2))
