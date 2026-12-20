import pandas as pd,numpy as np,gzip,re
from Bio import Align
from Bio.Align import substitution_matrices
root='../../../analysis/sorting_draft/'
df=pd.read_csv(root+'results/shortlist/shortlist_loci_genes.tsv.gz',sep='\t')
f=open('../P020/ids').read().strip()
df=df[df.focal_family==f]
foc=df[df.offset==0].set_index(['genome','contig','focal_index'])
w=df.join(foc.strand.rename('s'),on=['genome','contig','focal_index'])
w=w[(w.s==w.strand)&(w['index']==w.focal_index+np.where(w.s=='+',-1,1))&(w.pfam=='ADH_N,ADH_N_assoc,ADH_zinc_N')]
print(w.family.value_counts())
k=w.family.mode()[0]
seq={}
for rec in gzip.open('../P158/members.gz','rt').read().split('>')[1:]:
 header,*lines=rec.splitlines()
 if '#' not in header:family=header;continue
 if family!=k:continue
 gene,l,h,s,meta=header.split(' # ')
 seq.setdefault(gene.split('::')[0],{})[gene]=(''.join(lines),int(l),int(h),s,'partial=00' in meta)
tax=pd.read_csv(root+'inputs/taxonomy_r232.tsv',sep='\t').set_index('genome').canonical_gtdb_r232_classification
pairs=[]
for r in w[w.family==k].itertuples():
 g=r.genome
 a=seq[g]
 if len(a)!=2 or len(foc.loc[[g]])!=1:continue
 x=r.gene;y,=set(a)-{x}
 if not all(t[-1] for t in a.values()):continue
 assert a[x][1:4]==(r.start,r.end,'1' if r.s=='+' else '-1')
 assert all(t[2]-t[1]+1==3*(len(t[0])+1) for t in a.values())
 pairs.append([tax[g].split(';')[3],x,y,a[x][0],a[y][0]])
pairs.sort()
assert pairs==pd.read_csv('pairs.tsv',sep='\t',header=None).values.tolist()
delta=[len(a)-len(b) for o,x,y,a,b in pairs]
print('length difference',min(delta),np.median(delta),max(delta),sum(d>0 for d in delta))
M=np.load('matrix.npy')
B=substitution_matrices.load('BLOSUM62')
m=Align.PairwiseAligner(substitution_matrix=B,open_gap_score=-10,extend_gap_score=-.5)
def sim(a,b):
 u,v=m.align(a,b)[0]
 return np.array([sum(i==j for i,j in zip(u,v)),sum(min(a.count(i),b.count(i)) for i in set(a)),min(len(a),len(b))])/max(len(a),len(b))
scores=[]
for i,(o,x,y,a,b) in enumerate(pairs):
 vals={}
 for j,(p,_,_,c,d) in enumerate(pairs):
  if o==p:continue
  if i<j:
   t=(sim(a,c)-sim(a,d)-sim(b,c)+sim(b,d))/2
   vals[j]=t
 scores.append(vals)
out=[]
for i,(o,x,y,a,b) in enumerate(pairs):
 v={}
 for j,(p,*_) in enumerate(pairs):
  if p!=o:v.setdefault(p,[]).append(scores[min(i,j)][max(i,j)])
 out.append([o,x,y,len(a),len(b),*np.mean([np.mean(t,axis=0) for t in v.values()],axis=0)])
d=pd.DataFrame(out,columns='order upstream other length1 length2 alignment counts length'.split())
d.to_csv('direct.tsv',sep='\t',index=False)
print(d.iloc[:,5:].agg(['min','max']))
print((d.iloc[:,5:]>1e-10).sum())
print('alignment cells differing on ties',sum(abs(M[0,i,j]-t[0])>1e-10 for i,row in enumerate(scores) for j,t in row.items()))
