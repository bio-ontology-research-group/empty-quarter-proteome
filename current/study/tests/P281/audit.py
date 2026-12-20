import pandas as pd
p=pd.read_table('../P083/results.tsv')
a=pd.read_table('../P280/results.tsv')
b=pd.read_table('results.tsv')
m=a.merge(p[p.genome.isin(a.genome)],on='genome',validate='1:1')
assert len(m)==16 and m.both.all() and (m.strand_x==m.strand_y).all()
assert all(int(x.split('_')[-1])-int(y.split('_')[-1])==2*j for x,y,j in zip(m.gene,m.gene_c,m.offset))
r=b[b['rank']==0]
assert len(r)==46==r.genome.nunique() and r.order.nunique()==14 and len(b)==273
assert set(a.genome).isdisjoint(b.genome)
assert b.hit.sum()==r.hit.sum()==1 and r[r.hit].family.item()==a.family.mode().item()
assert b.groupby('genome').size().between(4,6).all()
for _,x in b.groupby('genome'):
 assert (abs(x.length-x.length.iloc[0])<=.25*x.length.iloc[0]).all()
 assert (abs(x.fraction-x.fraction.iloc[0])<=.1).all()
assert open('forward').read().splitlines()[0]=='edge DUF1529 2 120 17 134 154.5'
print('16 linked strict pairs, 46 disjoint targets, 227 controls, 1 target hit, partial upstream domain 119 positions')
