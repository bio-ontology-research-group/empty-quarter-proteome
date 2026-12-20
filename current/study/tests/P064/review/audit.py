from collections import Counter, defaultdict
import csv,gzip
from pathlib import Path
src=Path('../../P041')
family=next(csv.DictReader(open('../../P040/windows'),delimiter='\t'))['focal_family']
meta={r['genome']:(r['order'],int(r['pass90'])) for r in csv.DictReader(open(src/'counts.tsv'),delimiter='\t')}
A,B,C,D='ko:K06718 ko:K00836 ko:K06720 ko:K10674'.split()
calls=defaultdict(list)
hits=set()
genes={}
for line in gzip.open(src/'bins.gz','rt'):
 g,t,i,x,y,s,gid,f,*rest=line.split('\t')
 k=rest[5].split(',')
 key=(g,t)
 if key not in genes:genes[key]=[]
 genes[key].append((int(x),int(i),s,k if k!=['-'] else []))
 if C in k and f==family:calls[g].append((t,int(i)))
 if D in k:hits.add(g)
out=[]
for g,ids in calls.items():
 if len(ids)!=1:continue
 t,i=ids[0]
 seq=sorted(genes[g,t])
 idx=[v[1] for v in seq]
 assert idx==sorted(set(idx))
 j=idx.index(i)
 if min(j,len(seq)-1-j)<5:continue
 window=seq[j-5:j+6]
 local=any(D in v[3] for v in window[:5]+window[6:])
 s=window[5][2]
 assert s in '+-'
 if s=='-':window.reverse()
 a,b,c=window[3:6]
 same=a[2]==b[2]==s
 win=same and A in a[3] and B in b[3]
 exact=win and a[3]==[A] and b[3]==[B] and c[3]==[C]
 rev=same and B in a[3] and A in b[3]
 out.append((g,*meta[g],local,g in hits,win,exact,rev,s))
with open('independent.tsv','w') as stream:
 w=csv.writer(stream,delimiter='\t')
 w.writerow('genome order pass90 local any win exact reverse strand'.split())
 w.writerows(sorted(out))
for loc in [False,True]:
 u=[r for r in out if r[3]==loc]
 for name,v in [('all',u),('pass',[r for r in u if r[2]]),('D',[r for r in u if r[4]]),('noD',[r for r in u if not r[4]])]:
  print(loc,name,len(v),len(set(r[1] for r in v)),*[sum(r[i] for r in v) for i in [5,6,7]])
 if loc:continue
 groups=sorted(set(r[1] for r in u))
 counts=[(sum(r[5] for r in u if r[1]==o),sum(r[1]==o for r in u)) for o in groups]
 print(groups,counts)
 total=sum(r[5] for r in u)
 omit=[(total-n)/(len(u)-d) for n,d in counts]
 print(min(omit),max(omit))
 import numpy as np
 draws=np.random.default_rng(64).integers(len(groups),size=(20000,len(groups)))
 a,b=np.array(counts)[draws].sum(axis=1).T
 print(np.quantile(a/b,[.025,.975]))
