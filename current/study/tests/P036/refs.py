from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
for p in ['3V5U','4KPP','4K1C','5HXE']:
 r=[a for a in PDBParser(QUIET=True).get_structure('',p+'.pdb')[0]['A'] if a.id[0]==' ']
 print('>'+p)
 print(''.join(seq1(a.resname) for a in r))
 open(p+'.num','w').write(' '.join(str(a.id[1]) for a in r))
