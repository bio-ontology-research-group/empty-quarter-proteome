import pandas as pd
exec(open('../P159/pairs.py').read().split('pairs=[]')[0])
exec(open('../P160/interval.py').read().split('def score')[0])
def spans(label,ss):
 n=len(ss)
 if n%2:ss=ss+[ref]
 rows=[['','','',*ss[i:i+2]] for i in range(0,len(ss),2)]
 maps2=maps(label,rows)
 return [m[116]-m[85]-1 if valid(s,m,81) and valid(s,m,116) else None for s,m in zip(ss,[x for pair in maps2 for x in pair])][:n]
assert spans('toy',[ref,ref[:100]+'A'*8+ref[100:],ref+'A'*8])==[30,38,30]
used={x for r in read('../P161/matched.tsv') for x in r[1:3]}
d=pd.read_csv('../P161/census.tsv',sep='\t').query('marker==0 and comp>=90 and contam<=5').copy()
d=d[~d.gene.isin(used)&(d.order.str.len()>3)&(d.family.str.len()>3)]
for g,x in zip(d.mag,d.gene):
 assert len(by[g])==1 and by[g][0][:2]==(x,True) and not markers[g]
d=d[d.mag.map(lambda g:len(by[g][0][2])>=200)]
d['half']=d.order.map({o:i%2 for i,o in enumerate(sorted(set(d.order)))})
ss=[by[g][0][2] for g in d.mag]
print(len(ss),d.order.nunique(),spans('one',ss[:1]))
d['span']=pd.array(spans('all',ss),dtype='Int64')
d.to_csv('coverage.tsv',sep='\t',index=False)
print(d.span.value_counts(dropna=False))
z=d.assign(short=d.span.eq(30),long=d.span.eq(38)).groupby(['half','order','family'])[['short','long']].sum()
z['bound']=z.min(axis=1)
a=z.groupby(level=[0,1]).sum()
a.to_csv('orders.tsv',sep='\t')
print(a[a.bound>0],a.groupby(level=0).sum(),a[a.bound>=3].groupby(level=0).size())
