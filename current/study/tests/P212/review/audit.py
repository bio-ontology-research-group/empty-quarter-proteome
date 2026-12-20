from pathlib import Path
import pandas as pd
base = Path(__file__).resolve().parents[4] / "analysis"
s = pd.read_table(base / 'submission/files/SupplementaryData3.tsv')
s = s[s.cooc_group.isin(['M12','M116'])].copy()
s['key'] = s.family.str.split('::').str[-1].map({'F33PRr1_1456961_16':'R','F27Dr1_263647_7':'F','V30PRr1_1521815_49':'M'})
assert sorted(s.key)==list('FMR')
d = base / 'sorting_draft'
l = pd.read_table(d/'results/shortlist/shortlist_loci_genes.tsv.gz',usecols=['genome','gene','offset','contig','index','family','focal_family','focal_index'])
l = l[l.offset.eq(0)].merge(s[['family','key']],on='family')
assert (l.family==l.focal_family).all() and (l['index']==l.focal_index).all() and l.gene.is_unique
assert (l.groupby('key').size()==s.set_index('key').n_genes.sort_index()).all()
def score(c,i):
    a = pd.DataFrame()
    for x,y in ['RF','RM','FM']:
        a[x+y] = (i[x]-i[y]).abs().eq(1).astype(float).where(c[x]==c[y])
    return a
assert score(pd.DataFrame([list('aaa')]*2,columns=list('RFM')),pd.DataFrame([[6,5,4],[1,3,5]],columns=list('RFM'))).values.tolist()==[[1,0,1],[0,0,0]]
n = pd.crosstab(l.genome,l.key)
print('triple',n.min(axis=1).gt(0).sum())
l=l[l.genome.isin(n.index[n.eq(1).all(axis=1)])]
a=score(*(l.pivot(index='genome',columns='key',values=v) for v in ['contig','index']))
b=a.dropna()
t=pd.read_table(d/'inputs/taxonomy_r232.tsv',index_col='genome').canonical_gtdb_r232_classification.str.split(';').str[3].replace('o__',None)
print('single',len(a),'bounds',a.fillna(0).sum(),a.fillna(1).sum())
print('same',len(b),b.value_counts(),b.mean())
print('missing order',t.loc[b.index].isna().sum())
o=b.groupby(t).mean()
print(len(o),o.mean(),b.groupby(t).size().sort_values().tail())
