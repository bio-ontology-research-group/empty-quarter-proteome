from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1
from pathlib import Path
import random
def seq(p):
 return seq1(''.join(l[19:70].replace(' ','') for l in Path(p+'.pdb').read_text().splitlines() if l.startswith('SEQRES') and l[11]=='A'))
p='../../literature/P046/primary/'
g,a,t=seq('3POP')[3:],seq(p+'2IPI')[19:],seq(p+'5D79')
al=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def call(s):
 out=[]
 for r,i in [(g,64),(a,69)]:
  assert r[i]+r[i+60]=='HC'
  m=r[:i]+'X'+r[i+1:i+60]+'X'+r[i+61:]
  h=al.align(m,s)[0]
  j=h.inverse_indices[0]
  mat=h.indices
  k=[mat[1,x] if x>=0 else -1 for x in j]
  out.append((int(h.score),sum(x>=0 for x in k),*[int(k[x]) for x in (i,i+60)],*[sum(k[y]>=0 and r[y]==s[k[y]] for y in range(x-10,x+11) if x!=y) for x in (i,i+60)]))
 return out
if __name__=='__main__':
 for s in (g,a,t,t[::-1],g[::-1]):print(len(s),call(s))
