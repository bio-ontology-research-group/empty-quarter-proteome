import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
def adjacent(a,b,s):return b-a==(1 if s=='+' else -1)
assert adjacent(1,2,'+') and adjacent(2,1,'-') and not adjacent(1,3,'+') and not adjacent(1,2,'-')
F=open('../P044/ids').read().strip()
D='../../../analysis/sorting_draft/'
x=pd.read_table('genes.gz',compression='gzip',header=None,keep_default_na=False)
x.columns='g c i start end strand gene family dark id product og cog ko pfam desc'.split()
assert x.gene.is_unique
m=x[x.family==F].set_index('gene')
y=pd.read_table('../P044/calls.tsv',dtype={'partial':str}).set_index('gene')
assert set(m.index)==set(y.index) and len(m)==64
z=pd.concat([a[(a.focal_family==F)&(a.offset==0)] for a in pd.read_table(D+'results/shortlist/shortlist_loci_genes.tsv.gz',chunksize=40000)]).set_index('gene')
for k,j in zip('g c i start end strand'.split(),'genome contig index start end strand'.split()):assert (m[k]==z.loc[m.index,j]).all()
t=pd.read_table(D+'inputs/taxonomy_r232.tsv',index_col=0)
n=x[x.ko.str.contains(r'\bK00404\b')]
o=x[x.ko.str.contains(r'\bK00405\b')]
def links(a,b):
 p=a.reset_index().merge(b.reset_index(),on=['g','c','strand'])
 return p[[adjacent(i,j,s) for i,j,s in zip(p.i_x,p.i_y,p.strand)]]
def separate(a,b):return set(links(a[a.family!=F],b[b.family!=F]).g)
s=separate(n,o)
print('background',len(s-set(m.g)))
assert len(s-set(m.g))>=100
m['pair']=m.g.isin(s)
m['reverse']=m.g.isin(separate(o,n))
m['N']=m.g.isin(n.g)
m['direct']=m.index.isin(links(n,m).gene_y)
m['ranked']=y.context=='ranked'
m['order']=m.g.map(t.iloc[:,-1].str.split(';').str[3])
m['hq']=m.g.map((t.checkm_completeness>=90)&(t.contamination<=5))
m['use']=y.partial.eq('00')&~m.g.duplicated(keep=False)&m.order.str.len().gt(3)
m.to_csv('results.tsv',sep='\t')
a=m[m.use]
cols=['pair','reverse','N','direct']
for b in (m,a,a[a.hq],a[a.ranked]):print(len(b),b[cols].sum().to_dict())
q=a.groupby('order').pair.agg(['size','sum','mean'])
print(q)
assert len(a)>=30 and len(q)>=6
v=q['mean'].to_numpy()
print(v.mean(),np.quantile(np.random.default_rng(62).choice(v,(20000,len(v))).mean(1),[.025,.975]),min((v.sum()-v)/(len(v)-1)))
