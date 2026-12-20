import gzip,pandas as pd,sys
print(sys.version,pd.__version__)
a=pd.read_table('../P105/bins.tsv',index_col=0)
a=a[a[list('ABC')].min(axis=1)>0]
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';').str[3]
def call(k):return set(k.split(','))&{'ko:K15783','ko:K15784'}
assert len(call('ko:K15783,-'))==1 and not call('ko:K157840')
print(len(a),t.loc[a.index].nunique())
s={k:set() for k in ['ko:K15783','ko:K15784']}
for l in gzip.open('../P041/bins.gz','rt'):
 r=l.split('\t')
 if r[0] in a.index:
  z=call(r[13])
  if len(z)==1:s[z.pop()].add(r[0])
for k,g in s.items():print(k,len(g),t.loc[sorted(g)].value_counts().to_dict())
