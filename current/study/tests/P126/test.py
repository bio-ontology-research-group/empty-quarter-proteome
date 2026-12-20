import re,collections,numpy as np
def score(s):
 p=min((i for i in range(4,41) if s[i-1]=='C'),key=lambda i:abs(i-23))
 b=15<=p<=35
 return p,b,b and sum(a in group for a,group in zip(s[p-4:p-1],['LVI','ASTVI','GAS']))==2
assert score('M'*19+'LADC'+'A'*17)==(23,True,True)
assert score('M'*19+'DDDC'+'A'*17)==(23,True,False)
it=iter(open('../P116/ref.fa').read().splitlines())
raw=[]
for h,s,t in zip(it,it,it):
 i,g,k,f=h.split('|')
 if g!='NEGATIVE' or k not in ('SP','LIPO') or len(s)<40 or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):continue
 if 'C' not in s[3:40] or re.search('[LVI][ASTVI][GAS]C',s[:40]):continue
 raw.append((int(f)!=0,i,k,s,t))
def counts(r):return collections.Counter((x[0],x[2]) for x in r)
print('raw',counts(raw))
rows=[]
for r in sorted(raw):
 if any(r[1]==i or sum(a==b for a,b in zip(s,r[3]))>=.4*min(len(s),len(r[3])) for _,i,_,s,_ in rows):continue
 rows.append(r)
print('filtered',counts(rows))
with open('panel.tsv','w') as out:
 for f,i,k,s,t in rows:print(int(f),i,k,sep='\t',file=out)
if any(counts(rows)[f,k]<n for f,n in enumerate([25,50]) for k in ('SP','LIPO')):quit('insufficient')
for f in [False,True]:
 groups=[]
 for label in ('LIPO','SP'):
  values=[]
  for a,i,k,s,t in rows:
   if f!=a or k!=label:continue
   p,b,h=score(s)
   values.append([not x if k=='SP' else x and p==len(t)-len(t.lstrip('L'))+1 for x in [b,h]])
  groups.append(np.array(values,dtype=float))
  print(f,label,len(values),groups[-1].sum(0))
 l,r=[x.mean(0) for x in groups]
 gain=np.diff((l+r)/2)[0]
 print('gain',gain)
 if l[1]<.5 or r[1]<.85 or gain<.1:quit('failed')
 if f:
  rng=np.random.default_rng(126)
  print(np.quantile(sum(rng.choice(np.diff(x).flatten(),(2000,len(x))).mean(1) for x in groups)/2,[.025,.975]))
