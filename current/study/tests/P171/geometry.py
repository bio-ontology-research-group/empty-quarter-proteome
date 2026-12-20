from Bio.PDB import PDBParser,ShrakeRupley
from Bio.PDB.DSSP import residue_max_acc
from Bio.SeqUtils import seq1
from Bio import Align
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
import numpy as np
align=Align.PairwiseAligner(mode='global',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
refs=[]
data=[]
for path,chains,lig in [('P047/1N5W','ACBDFE',[42,47,50,62,102,105,137,139]),('P168/external/7DQX','CBAFED',[42,47,50,62,101,104,137,139])]:
 file='../../literature/'+path+'.pdb'
 s=seq1(''.join(''.join(l.split()[4:]) for l in open(file) if l.startswith('SEQRES') and l.split()[2]==chains[0]))
 refs.append(s)
 m=PDBParser(QUIET=True).get_structure('r',file)[0]
 for c in m:
  for r in list(c):
   if r.id[0]!=' ':c.detach_child(r.id)
 small=m[chains[0]]
 assert s[41]=='C' and small[42].resname=='CYS'
 def xyz(r):return np.array([a.coord for a in r.get_atoms() if a.element!='H'])
 trees=[cKDTree(xyz(m[c])) for c in chains[1:]]
 assert trees[0].query(xyz(small)+1000)[0].min()>500
 ShrakeRupley().compute(small,level='R')
 d={}
 for r in small:
  i=r.id[1]
  assert seq1(r.resname)==s[i-1]
  dist=[t.query(xyz(r))[0].min() for t in trees]
  d[i]=(i in lig,r.sasa/residue_max_acc['Wilke'][r.resname],*dist)
 print(path,chains,np.min(list(d.values()),axis=0))
 data.append(d)
groups=[[],[]]
for a,b in (align.align(*refs)[0].indices.T+1):
 if a not in data[0] or b not in data[1]:continue
 x,y=data[0][a],data[1][b]
 if x[0] or y[0] or min(x[1],y[1])<.1 or min(x[3],y[3],x[6],y[6])<=5:continue
 if max(x[2],y[2])<=5:g=0
 elif min(x[2],y[2],x[5],y[5])>8:g=1
 else:continue
 groups[g].append([a,b,(x[1]+y[1])/2,int(refs[0][a-1]==refs[1][b-1]),x[2],y[2]])
print(list(map(len,groups)))
u,v=map(np.array,groups)
cost=abs(u[:,None,2]-v[:,2])
i,j=linear_sum_assignment(cost+.2*abs(u[:,None,3]-v[:,3]))
print(cost[i,j].mean())
np.savetxt('match.tsv',np.c_[u[i],v[j]],fmt='%.5g',delimiter='\t')
assert len(i)>=8 and cost[i,j].mean()<=.1
