import pandas as pd
d=pd.read_table('../P044/calls.tsv',dtype={'partial':str})
d=d[(d.partial=='00')& ~d.genome.duplicated(False)]
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')
x=d.merge(t,validate='1:1',on='genome')
g=pd.read_table('../P062/genes.gz',compression='gzip',header=None)
b=g[g[13]=='ko:K00405']
idx=set(zip(b[0],b[1],b[2],b[5]))
s={r[0] for r in g[g[13]=='ko:K00404'].values if (r[0],r[1],r[2]+(1 if r[5]=='+' else -1),r[5]) in idx}
x['pair']=x.genome.isin(s)
x['order']=x.canonical_gtdb_r232_classification.str.split(';').str[3]
def check(y):
 z=pd.read_table('../P062/results.tsv')
 pd.testing.assert_series_equal(y.set_index('genome').pair.sort_index(),z[z.use].set_index('g').pair.sort_index(),check_names=False)
check(x)
bad=x.copy()
bad.loc[0,'pair']=not bad.loc[0,'pair']
try:check(bad)
except AssertionError:print('rejected altered pair')
else:raise AssertionError
a=x.groupby('order').pair.mean()
h=x.query('checkm_completeness>=90 and contamination<=5').groupby('order').pair.mean()
print(pd.__version__,len(x),a.mean(),a[h.index].mean(),h.mean(),h.between(0,1,inclusive='neither').sum())
print(x[~x.order.isin(h.index)].pair.agg(['sum','size']))
