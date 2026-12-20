import pandas as pd,sys,gzip,collections
from pathlib import Path
p=Path('../../../analysis/sorting_draft/inputs')
print(sys.version,pd.__version__)
w=pd.read_table('../P040/windows',keep_default_na=False)
m=w.focal_family.unique().item()
def near(x,y):return x[0]==y[0] and 0<abs(x[1]-y[1])<=5
def has(s,k):return 'ko:'+k in s.split(',')
assert near(('a',6),('a',1)) and not near(('a',7),('a',1)) and not near(('a',1),('b',2))
assert not has('ko:K106740','K10674')
t=pd.read_table(p/'taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';').str[3]
bad=set(open(p/'excl_pass90.txt').read().split())
z=collections.defaultdict(list)
for line in gzip.open('bins.gz','rt'):
 g,ct,i,st,en,s,id,f,_,_,prod,_,_,ko,_,_=line.split('\t')
 z[g,ct].append((int(i),id,f,s,ko,prod))
a={g:[[],[],[]] for g in set(w.genome)}
focal=set()
diff=0
for (g,ct),rows in z.items():
 assert len(set(r[0] for r in rows))==len(rows)
 for j,(i,id,f,s,k,prod) in enumerate(sorted(rows)):
  if f==m:focal.add(id)
  flags=[f==m and has(k,'K06720'),has(k,'K10674'),prod.lower() in ('ectoine hydroxylase','ectoine dioxygenase')]
  diff+=flags[1]!=flags[2]
  for b,ok in zip(a[g],flags):
   if ok:b.append((ct,j,s,5<=j<len(rows)-5))
assert focal==set(w[w.offset==0].gene)
out=[]
for g,(c,d,pdct) in sorted(a.items()):
 row=[g,t[g],int(g not in bad),len(c),int(all(x[3] for x in c))]
 for b in [d,pdct]:
  pairs=[x[2]==y[2] for x in c for y in b if near(x,y)]
  row.extend([len(b),len(pairs),sum(pairs)])
 out.append(row)
 if len(out)==1:print('pilot',row)
u=pd.DataFrame(out,columns='genome order pass90 c full d local same p plocal psame'.split())
u.to_csv('counts.tsv',sep='\t',index=False)
print(len(u),u.sum(numeric_only=True),diff)
v=u[u.c>0]
print('carriers',len(v),'discordant',sum((v.d>0)!=(v.p>0)))
for tag,h in [('KO',v[v.d>0]),('pass',v[(v.d>0)&(v.pass90==1)]),('product',v[v.p>0])]:
 loc=h.plocal if tag=='product' else h.local
 print(tag,len(h),sum(loc==0),sum((loc==0)&(h.full==1)),sum(h.full),sum(h.c>1),sum(h.d>1),sum(loc),sum(h.same))
 if tag=='KO':
  r=h.assign(miss=loc==0).groupby('order').miss.agg(['size','sum'])
  r['omit']=(sum(loc==0)-r['sum'])/(len(h)-r['size'])
  r.to_csv('orders.tsv',sep='\t')
  print(len(r),r.omit.agg(['min','max']))
