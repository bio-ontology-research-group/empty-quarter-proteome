exec(open('audit.py').read().split("if 'pilot'")[0])
from Bio import pairwise2
import numpy as np
other=set()
for line in open('independent/out'):
 z=line.split()
 if len(z)==6 and '::' in z[0]:g=z[0].split('::')[0]
 if z[0]=='ordered':other.add((g,z[1]))
main=set()
for l in open('matches'):
 g,n,i,o,c,*v=l.split()
 assert n=='0' and c!='reverse'
 if c=='forward':main.add((g,i))
for g,i in sorted(main^other):
 print(g,i,(g,i) in main)
 for k in ['gene_x','gene_y']:
  x=S[T[T.g==g][k].item()];r=S[i]
  aa=A.align(x,r)
  p,q,score,a,b=pairwise2.align.localds(x,r,A.substitution_matrix,-11,-1,one_alignment_only=True)[0]
  assert score==aa.score
  def stats(p,q):return sum(u!='-' and v!='-' for u,v in zip(p,q)),sum(u==v for u,v in zip(p,q))
  print(len(aa),score,stats(aa[0][0],aa[0][1]),stats(p[a:b],q[a:b]))
for g in T.g[:4]:
 print(g,len({i.split('::')[0] for h,i in main&other if h==g}),len({i for h,i in main&other if h==g and D.at[i,'order']!=D.at[T[T.g==g].gene_x.item(),'order']}))
