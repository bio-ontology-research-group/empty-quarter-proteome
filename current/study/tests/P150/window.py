def n(i):
 c,j=i.rsplit('_',1)
 return {c+'_'+str(int(j)+k) for k in (-3,-2,-1,1,2,3)}
assert len(n('a_4')&{'a_'+str(i) for i in range(1,8)})==6 and 'b_3' not in n('a_4')
a={i:(g,f) for i,g,f in map(str.split,open('tests/P150/ids'))}
for i,(g,f) in a.items():
 if f=='1':print(i,g,len(n(i)&a.keys()))
