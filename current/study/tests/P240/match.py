from domains import profiles
import gzip,collections,platform
print(platform.python_version())
dual,anyhit=profiles('pool')
tax=dict(map(str.split,open('taxonomy')))
bad=set(open('exclude').read().split())
bins={i.split('::')[0] for i in dual}-bad
print('raw',len(dual),len(bins),'excluded bins',len(bad))
seq={}
with gzip.open('members.gz','rt') as f:
 for h in f:
  i=h[1:].strip(); s=next(f).strip()
  if i.split('::')[0] in bins:
   assert i not in seq
   seq[i]=s
def count(s):return sum(s.count(c) for c in "DEKR")
def similar(i,j):
 a,b=seq[i],seq[j]
 return .75<=len(b)/len(a)<=1.25 and 20*abs(count(a)*len(b)-count(b)*len(a))<=len(a)*len(b)
d=collections.defaultdict(list)
with gzip.open('candidates.gz','rt') as f:
 for line in f:
  i,j,af,nf,g,l,m=line.split()
  if i in seq and j in seq and int(l)==3*(len(seq[i])+1) and int(m)==3*(len(seq[j])+1):
   d[i.split('::')[0]].append((i,j,af,int(g)))
out=open('matched.tsv','w')
print('order bin anchor near af control cn cf diag'.replace(' ','\t'),file=out)
A=set();B=set();O=set();N=set();allA=set()
for b,rows in d.items():
 for i,j,af,g in rows:
  if i not in dual:continue
  allA.add(i)
  for k,h,cf,t in rows:
   if k in anyhit or {i,j}&{k,h} or abs(g-t)>100 or not similar(i,k):continue
   print(tax[b],b,i,j,af,k,h,cf,int(similar(j,h)),sep='\t',file=out)
   A.add(i);B.add(b);O.add(tax[b]);N.update([j,h])
out.close()
print('eligible',len(allA),'matched',len(A),len(B),len(O),'neighbours',len(N))
assert len(B)>=30 and len(O)>=10
with open('near.fa','w') as f:
 for i in sorted(N): print('>'+i,seq[i],sep='\n',file=f)
