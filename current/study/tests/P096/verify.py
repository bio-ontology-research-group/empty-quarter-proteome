import pandas as pd
a=pd.read_table('eligible.tsv')
b=pd.read_table('independent/eligible.tsv')
assert sorted(zip(a.g,a.fam,a.gen,a.hit))==sorted(zip(b.genome,b.family,b.genus,b.hit))
g=a.groupby(['gen','hq']).hit.nunique()
assert g[g==2].index.get_level_values(0).nunique()==14
assert a.groupby('gen').hit.nunique().eq(2).sum()==17
print('all 282 match',len(a),a.hit.sum(),a.groupby('gen').size().gt(1).sum())
p='../../../analysis/sorting_draft/inputs/'
m=pd.read_table(p+'mag_index.tsv',index_col=1)
failed=set(open(p+'gunc_pg3_not_pass.txt').read().split())
ex=set(open(p+'excl_pass90.txt').read().split())
print(len(ex^(failed|set(m[m.completeness<90].index))),m.loc[a.g].groupby('quality_tier').completeness.min())
c=pd.read_table(p+'genome_traits.tsv',index_col=0).completeness
assert ex==failed|set(c[c<90].index)
assert c[a.g].min()>=90 and not failed.intersection(a.g)
print('catalogue min',c[a.g].min())
# One diagnostic for source discrepancy, restrict to agreements only
z=a[a.g.map(m.completeness)>=90]
v=z.groupby(['gen','hq']).hit.nunique()
print('also requiring index >=90',len(z),v[v==2].index.get_level_values(0).nunique())
