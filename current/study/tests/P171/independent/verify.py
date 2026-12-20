import gzip,csv,collections
from Bio import Align,SeqIO,pairwise2
from Bio.PDB import PDBParser,ShrakeRupley
from Bio.PDB.DSSP import residue_max_acc
import numpy as np
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
mat=Align.substitution_matrices.load('BLOSUM62')
score=dict(mat)
a=Align.PairwiseAligner(substitution_matrix=mat,open_gap_score=-11,extend_gap_score=-1)
def mapping(s,t,alt=False):
 if alt:x,y=pairwise2.align.globalds(s,t,score,-11,-1,one_alignment_only=True)[0][:2]
 else:x,y=a.align(s,t)[0]
 i=j=0; d={}
 for l,r in zip(x,y):
  i+=l!='-'; j+=r!='-'
  if '-' not in (l,r):d[i]=j
 return d
def geom(path,S,M,L):
 f='../../../literature/'+path+'.pdb'
 ref=next(str(r.seq) for r in SeqIO.parse(f,'pdb-seqres') if r.id.endswith(':'+S))
 skip={int(l[22:26]) for l in open(f) if l.startswith('LINK') and l[21]==S and 'FES' in l}
 assert len(skip)==8
 sub=PDBParser(QUIET=True).get_structure('x',f)[0][S]
 for r in list(sub):
  if r.id[0]!=' ': sub.detach_child(r.id)
 ShrakeRupley().compute(sub,level='R')
 atoms=[(l[21],int(l[22:26]),list(map(float,l[30:54].split()))) for l in open(f) if l.startswith('ATOM') and l[16]!='B' and l[76:78].strip()!='H']
 xyz=lambda c:np.array([v for ch,i,v in atoms if ch in c])
 sm=xyz(S)
 assert cdist(sm+500,xyz(M)).min()>200
 nums=np.array([i for ch,i,v in atoms if ch==S])
 d1=cdist(sm,xyz(M)).min(1)
 d2=cdist(sm,xyz(L)).min(1)
 out={}
 for r in sub:
  n=r.id[1]; acc=r.sasa/residue_max_acc['Wilke'][r.resname]
  if n in skip or acc<.1 or d2[nums==n].min()<=5:continue
  out[n]=(d1[nums==n].min(),acc)
 return ref,out
x,u=geom('P047/1N5W','A','CF','BE')
y,v=geom('P168/external/7DQX','C','BE','AD')
h=[];b=[]
for i,j in mapping(x,y).items():
 if i in u and j in v:
  p,q=u[i][0],v[j][0]
  z=(i,j,(u[i][1]+v[j][1])/2,x[i-1]==y[j-1])
  if max(p,q)<=5:h.append(z)
  if min(p,q)>8:b.append(z)
cost=[[abs(l[2]-r[2])+.2*(l[3]!=r[3]) for r in b] for l in h]
pairs=[(h[i],b[j]) for i,j in zip(*linear_sum_assignment(cost))]
print('geometry',len(h),len(b),np.mean([abs(i[2]-j[2]) for i,j in pairs]))
sites=[(i,j,m,n) for (i,j,*_),(m,n,*_) in pairs]
print(sites)
assert np.array_equal(sites,np.loadtxt('../match.tsv')[:,[0,1,6,7]])
def ok(t,alt=False):
 r=mapping(x,t,alt);s=mapping(y,t,alt)
 return {k for k,(i,j,m,n) in enumerate(sites) if r.get(i)==s.get(j) and i in r and r.get(m)==s.get(n) and m in r}
for t in x,y:
 print('pilot',len(ok(t)),len(ok(t[::-1])))
 assert len(ok(t))==15 and len(ok(t[::-1]))<12
src='../../P170/'
F={};seq={}
for rec in SeqIO.parse(gzip.open(src+'members.gz','rt'),'fasta'):
 if not rec.seq:fam=rec.id
 else:F[rec.id]=fam;seq[rec.id]=str(rec.seq)
both=set(open(src+'both').read().split())
rows=list(csv.DictReader(open(src+'sites.tsv'),delimiter='\t'))
for alt in False,True:
 for split in '01':
  orders=collections.Counter(); counts=collections.Counter()
  for row in rows:
   if row['split']!=split or row['mapped']!='1' or row['ctrlMapped']!='1':continue
   counts['initial']+=1
   g,c=row['upstream'],row['ctrl']
   if row['flagged']!='0' or F[g] not in both or F[c] not in both or F[g]==F[c] or abs(len(seq[g])-len(seq[c]))>25:continue
   counts['filtered']+=1
   if len(ok(seq[g],alt)&ok(seq[c],alt))>=12:
    counts['eligible']+=1;orders[row['order']]+=1
  print('pairwise2',alt,'split',split,counts,len(orders),orders,flush=True)
