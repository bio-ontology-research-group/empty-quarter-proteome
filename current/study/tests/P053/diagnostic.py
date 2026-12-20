from load_data import *
d=pd.read_table('../P052/copies.tsv').query('hit==1').set_index('gene_n')
v=d.loc[D.index].copy()
assert (v.f==D.f).all()
assert ((v.end_n-v.start_n+1)==3*(D.s.str.len()+1)).all()
print('distinct',D.s.nunique())
print(pd.crosstab(v[v.f].family_n,D.order).to_string())
print('overlap',len(set(v[v.f].family_n)&set(v[~v.f].family_n)))
wins=[]
for g,b in v.groupby('g'):
 p=v[v.f&(D.order!=D.order[b.index[0]])]
 idx=b.family_n.isin(p.family_n)
 wins.append(b.f[idx if idx.any() else ~idx].mean())
print('family',sum(wins),len(wins))
r=d.drop(v.index)
print(pd.crosstab(r.f,r.family_n.isin(v[v.f].family_n)),r.g.nunique())
common=v[v.f].family_n.mode()[0]
print('common',pd.crosstab(v.f,v.family_n==common),v[v.family_n==common].g.nunique())
print('family order mean',pd.Series(wins,index=sorted(v.g.unique())).groupby(D.groupby('g').order.first()).mean().mean())
