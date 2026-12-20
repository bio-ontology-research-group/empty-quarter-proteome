import pandas as pd
m=pd.read_table('map.tsv',names=['family','gene','complete','length'])
p=pd.read_table('panel.tsv')
h=pd.read_table('partner.tsv')
x=pd.read_table('query.tsv',names='gene ref ident cov qlen slen start end eval bits'.split()).merge(m,on='gene',validate='m:1')
assert len(x)==60531 and x.qlen.eq(x.length).all()
a=x[x.family.isin(p.family)]
b=x[x.gene.isin(h.gene)]
assert len(a)+len(b)==len(x)
for s in (a,b,a[a.slen>=1.5*a.qlen]):
 print(len(s),s.gene.nunique(),s.family.nunique(),s.ref.nunique())
print('shared',len(set(a.ref)&set(b.ref)))
assert not set(a.ref)&set(b.ref)
p.set_index('family')[['desc','members']].join(a.groupby('family').agg(queries=('gene','nunique'),targets=('ref','nunique'))).fillna(0).to_csv('coverage.tsv',sep='\t')
