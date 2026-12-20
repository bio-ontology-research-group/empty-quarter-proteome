import numpy as np,re
s=[re.sub('[a-z\\s]','',x.split('\n',1)[1])[10:111] for x in open('aligned').read().split('>')[1:]]
a=np.array(list(map(list,s)))
a=a[:,(a!='-').all(axis=0)]
print(a.shape)
assert a.shape==(24,72)
m=(a[:,None,:]==a[None,:,:]).sum(axis=2)
w=(a[:,None,:,None]==a[None,:,None,:]).sum(axis=(2,3))
for i in [0,1]:
 mask=np.fromfunction(lambda x,y:(x//2<y//2)&((x+y)%2==i),m.shape)
 print(mask.sum(),m[mask].sum(),mask.sum()*72,m[mask].mean()/72,w[mask].mean()/72**2)
