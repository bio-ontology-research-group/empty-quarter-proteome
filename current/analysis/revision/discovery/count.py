"""Count reads per gene and mate. A read counts when its aligned length is at least 90, it has at most five
mismatches and the midpoint of its alignment lies in exactly one gene (the rule of the sampled analysis)."""
import sys,pysam
from collections import defaultdict
from bisect import bisect_right
genes,bam,out,dump=sys.argv[1:]
d=defaultdict(list);n=0
with open(genes) as f:
    h=f.readline().rstrip('\n').split('\t');c,s,e=h.index('ct'),h.index('start'),h.index('end')
    for i,l in enumerate(f):
        x=l.split('\t');d[x[c]].append((int(x[s]),int(x[e]),i));n=i+1
for k in d:d[k].sort()
z=[[0]*n,[0]*n];aligned=[0,0];inf=float('inf')
with pysam.AlignmentFile(bam,'rb') as f:
    for a in f:
        m=0 if a.query_name.endswith('.1') else 1
        aligned[m]+=1
        if a.query_alignment_length<90 or a.get_tag('NM')>5:continue
        b=d.get(a.reference_name)
        if not b:continue
        mid=(a.reference_start+a.reference_end)//2
        j=bisect_right(b,(mid,inf,inf))
        ids=[i for st,en,i in b[max(0,j-5):j] if mid<en]
        if len(ids)==1:z[m][ids[0]]+=1
with open(out,'w') as h:
    for i in range(n):h.write(f'{z[0][i]}\t{z[1][i]}\n')
with open(out.replace('.part','.summary'),'w') as h:
    h.write(f'aligned_first={aligned[0]}\taligned_mate={aligned[1]}\tcounted_first={sum(z[0])}\tcounted_mate={sum(z[1])}\tdump={open(dump).read().strip().replace(chr(10)," ")}\n')
