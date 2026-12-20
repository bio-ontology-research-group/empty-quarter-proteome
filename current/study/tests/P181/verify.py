import pandas as pd
a=pd.read_table('windows.tsv')
f=pd.read_table('flanks.tsv').merge(a[['id','intact','order']],on='id')
d=f[(f.hits!='[]')&(f.intact==9)]
print(d.groupby('pfam').id.agg(['size','nunique']))
print(d[d.pfam.str.contains('HTH')].id.nunique())
print(d[d.compact][['order','offset','length','orientation','strand','family']])
print(a.query('intact==9').genome.nunique())
assert set(f[f.compact].gene)=={x.split()[3] for x in open('review/check.log') if x.strip().endswith(' True') and x.split()[0] in ('True','False')}
other={x.split()[3] for x in open('review/check.log') if x.startswith('True ') and 'HTH' in x}
assert len(other)==19 and other==set(d[d.pfam.str.contains('HTH')].gene)
assert d.id.nunique()==21 and d[d.compact].id.nunique()==3
