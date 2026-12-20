import re,gzip,pandas as pd,sys
def score(s):
 m=[a.start() for a in re.finditer('(?=C..C.{17}C..C)',s)]
 if len(m)!=1 or len(s)<=m[0]+25 or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):return None
 a=s[m[0]:m[0]+26]
 pair=a[15]+a[25]
 return pair,int(pair in ('RK','RQ')),int(pair[0] in 'RK' and pair[1] in 'KQR'),a.count('R')*(a.count('K')+a.count('Q'))/462
ref=open('../P045/1TJL.fa').readlines()[1].strip()
assert score(ref)[:2]==('RK',1) and score(ref[:128]+'A'+ref[129:])[1]==0 and score(ref[:138])==None
print(sys.version,pd.__version__)
d=pd.read_table('../P045/calls.tsv',index_col=0,dtype={'partial':str})
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
d['order']=[t[g].split(';')[3] for g in d.genome]
print('unplaced', (d.order.str.len()<=3).sum())
d['seen']=d.index.isin(d[d.m10].index[:10])
a={}
with gzip.open('../P045/members.gz','rt') as f:
 for h in f:
  s=next(f).strip()
  g=h[1:].split()[0]
  if g in d.index:
   assert g not in a and 'partial='+d.at[g,'partial'] in h and s.endswith(d.at[g,'tail']) and len(s)==d.at[g,'length']
   a[g]=score(s)
assert set(a)==set(d.index)
x=d.join(pd.DataFrame.from_dict({k:v for k,v in a.items() if v},orient='index',columns=['pair','joint','wide','random']),how='inner')
x=x[x.partial=='00']
x.to_csv('results.tsv',sep='\t')
def show(y):
 v=y[y.order.str.len()>3].groupby(['order','genome'])[['joint','wide','random']].mean().groupby(level=0).mean()
 print(len(y),sum(y.order.str.len()<=3),y.genome.nunique(),len(v),y.joint.sum(),y.wide.sum(),v.mean().tolist(),((v.joint.sum()-v.joint)/(len(v)-1)).agg(['min','max']).tolist(),y.pair.value_counts().head().to_dict())
z=x[x.m10]
for y in [z[~z.seen],z,z[~z.flagged & ~z.seen],z[z.seen]]:show(y)
c=x[~x.m10 & x.use & x.genome.isin(z.genome)]
show(c)
show(z[z.genome.isin(c.genome)])
print(c['order'].value_counts())
