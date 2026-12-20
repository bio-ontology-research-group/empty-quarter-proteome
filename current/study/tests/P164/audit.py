exec(open('../P105/run.py').read().split('def flags')[0])
t=pd.read_table('../P105/model.tsv',index_col=0)
assert set(t.index[t.x==1])==set(t.index)&ids
for k in ['size','completeness','contamination']:assert np.allclose(T.loc[t.index,k],t[k])
assert np.allclose(P.loc[t.index,'km_all'],t.km_all)
assert (T.loc[t.index,'stratum']==t.stratum).all()
def rows(f):
 return sorted(map(tuple,pd.read_table(f).iloc[:,:4].values))
assert rows('hits.tsv')==rows('check/linked.tsv')
keep=set(pd.read_table('hits.tsv').mag)
d=t[t.index.isin(keep)|(t.x==0)]
a=pd.get_dummies(d[['stratum','size','completeness','contamination']],columns=['stratum'],dtype=float).values
x=d.x.values
res=x-a@np.linalg.lstsq(a,x,rcond=None)[0]
print(len(keep),len(d),res@d.km_all/(res@x),d.order.eq('missing').sum())
print(d[d.groupby('stratum').x.transform('nunique')>1].groupby(d.stratum.str[0]).x.agg(['size','sum']))
j=d[d.groupby('stratum').x.transform('nunique')>1]
print(j.groupby(j.stratum.str[0]).stratum.nunique(),j.order.nunique())
print(T.loc[j[j.stratum.str.startswith('o__')].index,['family','order']].drop_duplicates())
print(T.loc[d.index,'trip'].value_counts())
