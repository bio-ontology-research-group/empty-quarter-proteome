from run import *
target=max(B,key=lambda k:len(B[k]))
h=[]
for (g,i,j),a in w.items():
 if slots(a):
  x=slots(a)[0]
  if x.get('pfam')==target and x['strand']==a[0]['strand']:h.append((g,T[g],x['family'],x['gene']))
print(target,len(G))
print(len(h),[len(set(t)) for t in zip(*h)])
assert len({g for g,o,k,y in h})==160
print(len(S&{g for g,o,k,y in h}))
print(c.Counter(x[2] for x in h))
print('overlap',len(A[max(A,key=lambda k:len(A[k]))]&{g for g,i,j,side,k,p in map(str.split,open('slots.tsv')) if k=='-'}))
with open('upstream.tsv','w') as f:
 for x in h:print(*x,sep='\t',file=f)
