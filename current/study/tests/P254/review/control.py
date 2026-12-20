from pathlib import Path
import gzip,statistics,collections
raw=Path('../../../../analysis/revision/order/raw')
src=raw.parents[2]/'sorting_draft/inputs'
m,_,v=Path('../../P028/panel').read_bytes().split()
E={}
for l in open('audit.tsv','rb'):
 g,o,u,f,a,t,s,k=l.split()
 if k in [b'hit',b'unlabelled',b'no_row',b'opposite',b'other']:
  E[g.split(b'::')[0]]=(o,k==b'hit')
assert len(E)==64
spw=set();vk=set()
for l in gzip.open(src/'og_annot.tsv.gz'):
 a=l.split(b'\t')
 if a[5]==b'SPW' and a[0]!=v:spw.add(a[0])
 if b'VKOR' in a[5].split(b','):vk.add(a[0])
st=gzip.open(raw/'strand.gz').read()
C={}
for n,l in enumerate(gzip.open(raw/'cluster.gz')):
 f,g=l.split()
 if g.split(b'::')[0] in E:
  C[g]=(f,1 if st[n]==49 else -1)
A=collections.defaultdict(list);cnt=collections.Counter()
for g,(f,s) in C.items():
 if f not in spw:continue
 c,i=g.rsplit(b'_',1)
 u=c+b'_'+str(int(i)-s).encode()
 if u not in C:cnt['edge']+=1;continue
 a,b=C[u]
 if a==m:cnt['m14']+=1;continue
 A[g.split(b'::')[0]].append(b==s and a in vk)
 cnt['eligible']+=1
print(cnt,len(A))
D=collections.defaultdict(list)
for h,x in A.items():
 o,y=E[h]
 D[o].append((y,statistics.mean(x)))
print(len(D),sum(map(sum,A.values())))
for j in ((0,1) if D else ()):
 print(statistics.mean(statistics.mean(r[j] for r in X) for X in D.values()))
