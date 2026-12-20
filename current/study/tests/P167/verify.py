import ast,sys
from Bio.PDB import PDBParser
s=PDBParser(QUIET=True).get_structure('s','../../literature/P066/'+sys.argv[1]+'.pdb')[0]
for j in (265,269,333):
 r=s['A'][j]
 print(j,r.resname,min((a-b,c.id,b.parent.id[1],b.name) for a in r if a.name not in ['CA','N','C','O'] for c in s if len(c)<200 and c.id!='A' for b in c.get_atoms() if b.parent.id[0]==' '))
rows=[l.split() for l in open('check/mafft.tsv')]
d={i:(v,[j+1 for j in ast.literal_eval(a)]) for i,v,a,b in (l.split('\t') for l in open('results.tsv'))}
assert len(rows)==184
for i,k,v,*idx in rows:assert d[i]==(v,list(map(int,idx))),i
print('all agree')
