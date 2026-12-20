from run import *
assert [i for i in R if i.endswith('369799_3')]==['V58PRr1__single_SemiBin_139::V58PRr1_369799_3'] and o(T)=='JACMPN01'
assert all(score(T,m,a)[3]=='M33' for m in D for a in list(O)+[None])
for a,b,n,expected in [(100,95,100,'M32'),(95,100,100,'M33'),(100,100,100,'?'),(95,99,100,'?'),(89,80,89,'?')]:
 D['unit']={T:'A'*146}
 for j in C:
  k=a if f(j)=='M32' else b
  D['unit'][j]='A'*k+'C'*(n-k)+'-'*(146-n)
 assert score(T,'unit')[3]==expected
print('target, joint decision and synthetic controls passed')
