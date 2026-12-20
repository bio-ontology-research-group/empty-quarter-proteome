from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser,ShrakeRupley
import json
ref=json.load(open('../../literature/P037/yjjx.json'))['sequence']['value']
c=PDBParser(QUIET=True).get_structure('e','../P191/1U5W.pdb')[0]['A']
ShrakeRupley().compute(c,level='R')
area={r.id[1]-3:r.sasa for r in c if r.resname=='THR'}
sites=[i for i in area if min(abs(area[i]-area[j]) for j in (8,9))<=35]
print(area,sites)
assert len(sites)>=4
aligner=Align.PairwiseAligner(substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
def mapping(s):
 a=aligner.align(ref,s)[0]
 return {int(i)+1:int(j) for i,j in a.indices.T if i>=0 and j>=0}
for s in [ref,ref[::-1]]:
 m=mapping(s)
 print(len(m),[s[m[i]] if i in m else '-' for i in sites])
assert mapping(ref)[8]==7 and mapping(ref[::-1]).get(8)!=7
