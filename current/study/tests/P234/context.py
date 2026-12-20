import pandas as pd,networkx as nx,platform
from fractions import Fraction
print(platform.python_version(),pd.__version__,nx.__version__)
def score(a,b,c,d):
 return (int(bool(a&c))+int(bool(b&d)),int(bool(a&d))+int(bool(b&c)))
assert score({1},{2},{1},{2})==(2,0) and score({1},{2},{2},{1})==(0,2) and score(*[{1}]*4)==(2,2)
e=pd.read_table('../P233/eligible.tsv').set_index('bin')
q=pd.read_table('../P233/queries.tsv').query('yes').set_index('bin')
p=pd.read_table('../P233/pairs.tsv').query('hit')
p=p[p['query'].isin(q.index)]
x=pd.read_table('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz',keep_default_na=False)
f='58Sr1__single_SemiBin_123::58Sr1_980504_63'
x=x[(x.focal_family==f)&x.genome.isin(e.index)]
w={}
for _,g in x.groupby(['genome','contig','focal_index']):
 d=g.set_index('offset')
 assert d.index.is_unique and (d['index']-d.focal_index==d.index).all()
 w[d.at[0,'gene']]=d
assert set(w)==set(e.a)|set(e.b)
def window(a,b):
 seen=set();sets=[]
 for k in (a,b):
  t=w[k]
  if not set(range(-2,3))<=set(t.index):return 'edge'
  u=t.loc[[-1,0,1]]
  if seen.intersection(t.loc[-2:2].gene) or f in set(u.loc[[-1,1],'family']):return 'linked'
  seen.update(t.loc[-2:2].gene)
  s=set(u.loc[[-1,1],'family'])
  if s&{'','-','NA'}:return 'unknown'
  sets.append(s)
 A,B=w[a].loc[0],w[b].loc[0]
 if A.contig==B.contig and max(A.start,B.start)<=min(A.end,B.end):return 'overlap'
 return sets
z={k:window(r.a,r.b) for k,r in e.iterrows()}
print(pd.Series([v if type(v)==str else 'ok' for v in z.values()]).value_counts())
rows=[];G=nx.Graph()
for t in p.itertuples():
 a,b=z[t.query],z[t.ref]
 if type(a)==str or type(b)==str:continue
 if Fraction(t.aa)<Fraction(t.ab):b=b[::-1]
 m,c=score(*a,*b)
 block=any(len(i&j)==2 for i in a for j in b)
 o=e.at[t.query,'order']
 if not rows: print('pilot',t.query,t.ref,a,b,m,c)
 rows.append([t.query,t.ref,o,t.order,m,c,block])
 if m!=c and not block:G.add_edge(o,t.order)
r=pd.DataFrame(rows,columns='query ref qo ro matched crossed block'.split())
r.to_csv('scores.tsv',index=False,sep='\t')
print(pd.crosstab(r.matched,r.crossed),len(p),len(r),len(G.edges),len(nx.max_weight_matching(G,maxcardinality=True)))
def count(d):return d.groupby('query').ro.nunique().reindex(q.index,fill_value=0)
good=r[(r.matched==2)&(r.crossed==0)]
unknown=p[~p['query'].isin(r['query'])|~p.ref.isin(r.ref)].rename(columns={'order':'ro'})
assert len(unknown)+len(r)==len(p)
out=pd.DataFrame(dict(order=q.order,available=count(r),dual=count(good),anymatch=count(r[r.matched>0]),either=count(r[r.matched+r.crossed>0]),upper=count(pd.concat([good,unknown]))))
out.to_csv('summary.tsv',sep='\t')
print(out, (out.iloc[:,1:]>=2).sum())
for t in good.itertuples():
 for k in (t.query,t.ref):
  for g in (e.at[k,'a'],e.at[k,'b']):
   print(w[g].loc[-1:1,['gene','family','pfam','strand']].to_string())
print('orders',r.qo.nunique(),r.ro.nunique())
