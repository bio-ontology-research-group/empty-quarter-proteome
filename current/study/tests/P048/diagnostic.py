from bound import *
tot=c.Counter()
with open('pairs','w') as f:
 for (g,t,j),a in w.items():
  s=a[0]['strand']; u=upstream(s)
  for i,r in a.items():
   if r['family']==mr:
    tot[i*u,'same' if r['strand']==s else 'opposite']+=1
    if i==u and r['strand']==s: print(a[0]['gene'],r['gene'],file=f)
print(tot)
print(sum(upstream(a[0]['strand']) in a for a in w.values()))
print(sum(out.values(),c.Counter()))
