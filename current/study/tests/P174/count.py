import sys
import pandas as pd
B=open('ids').readline().strip()
T=pd.read_table('../P105/model.tsv',usecols=['mag','order'],index_col=0)
d={q:(g,f) for g,q,f,a in map(str.split,open('roster'))}
old={g for g,f in d.values() if f==B}
assert old=={g for g,q,f in map(str.split,open('../P055/expected')) if f==B}
new=set()
for l in open('search.tsv'):
 q,t,*a=l.split();i,n,g,x,y=map(int,a)
 if i*10>=7*n and 5*(n-g)>=4*max(x,y):new.add(q)
domain={d[l[1:].strip()][0] for p in ['ref','search'] for l in open(p+'.fa') if l.startswith('>')}
add={d[q][0] for q in new}-old
print('hits, groups, old, added, domain',len(new),len({d[q][1] for q in new}),len(old),len(add),len(domain))
for k,s in [('old',old),('added',add),('domain',domain)]:
 T[k]=T.index.isin(s)
 print(k,T[k].sum(),T[T[k]].order.nunique())
shared=set(T[T.old].order)&set(T[T.added].order)-{'missing'}
print('shared',len(shared),T[T.added&T.order.isin(shared)].shape)
T.to_csv('flags.tsv',sep='\t')
if len(T[T.added&T.order.isin(shared)])<30 or len(shared)<5:print("STOP before geography");sys.exit(2)
