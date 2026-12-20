from Bio.PDB import PDBParser,ShrakeRupley
from Bio.Data.PDBData import residue_sasa_scales
from Bio.SeqUtils import seq1
from Bio import Align
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
import numpy as np
al=Align.PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1,mode='global')
def read(path,n,o):
 m=PDBParser(QUIET=True).get_structure('s',path)[0]
 t=cKDTree([a.coord for r in m[n] if r.id[0]==' ' for a in r if a.element!='H'])
 c=m[o]
 for r in list(c):
  if r.id[0]!=' ':c.detach_child(r.id)
 ShrakeRupley(n_points=300).compute(c,level='R')
 rs=list(c)
 return ''.join(seq1(r.resname) for r in rs),[r.id[1] for r in rs],np.array([min(t.query([a.coord for a in r if a.element!='H'])[0]) for r in rs]),np.array([r.sasa/residue_sasa_scales['Sander'][r.resname] for r in rs])
s,num,d,x=read('../../literature/P044/3mk7.pdb','A','B')
u,_,e,_=read('../../literature/P063/ref/8snh.pdb','E','F')
a=al.align(s,u)[0]
print(a)
ix,iy=a.indices
def group(i):return (10<=num[i]<=36,next(k for k in 'AVILM FWY STNQ DE KRH CGP'.split() if s[i] in k))
c=[];b=[]
for i,j in zip(ix,iy):
 if min(i,j)<0 or 65<=num[i]<=69 or x[i]<.1:continue
 if max(d[i],e[j])<=5:c.append(i)
 if min(d[i],e[j])>8:b.append(i)
cost=np.array([[abs(x[i]-x[j]) if group(i)==group(j) and abs(x[i]-x[j])<=.15 else 100 for j in b] for i in c])
pairs=[(c[i],b[j]) for i,j in zip(*linear_sum_assignment(cost)) if cost[i,j]<1]
print(len(c),len(b),len(pairs),pairs)
with open('ref.sto','w') as f:print('# STOCKHOLM 1.0','B '+a[0],'F '+a[1],'#=GC RF '+''.join('x' if i>=0 else '.' for i in ix),'//',sep='\n',file=f)
