from Bio import pairwise2 as p
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1
def seq(k):
 return seq1(''.join(''.join(l.split()[4:]) for l in open('../../literature/P158/'+k+'.pdb') if l.startswith('SEQRES') and l.split()[2]=='A'))
for g in (10,12):
 a,b,*_=p.align.globalds(seq('1llu'),seq('1ykf'),substitution_matrices.load('BLOSUM62'),-g,-.5,one_alignment_only=True)[0]
 j=next(i for i in range(len(a)) if len(a[:i+1].replace('-',''))==154)
 print(g,len(b[:j+1].replace('-','')),b[j])
print([l.strip() for l in open('../../literature/P158/1ykf.pdb') if l.startswith('LINK') and 'ZN A 354' in l])
