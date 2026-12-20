import pandas as pd,sys
print(sys.version,pd.__version__)
I='../../../analysis/sorting_draft/inputs/'
t=pd.read_table(I+'taxonomy_r232.tsv',index_col=0)
assert t.index.is_unique and set(t.index)==set(pd.read_table(I+'mag_index.tsv').mag_id)
x=pd.read_table('../P064/results.tsv',index_col=0)
assert x.index.is_unique and x.index.isin(t.index).all()
assert (x.pass90==~x.index.isin(open(I+'excl_pass90.txt').read().split())).all()
def mixed(v):return set(v)=={True,False}
assert not mixed([True,True]) and mixed([False,True])
assert x.loc['11PRr3__single_SemiBin_20','local']==1
x=x[x.abc].copy()
x[['family','genus','sp']]=t.iloc[:,-1].str.split(';',expand=True).iloc[:,4:7]
x['near']=x.local>0
x['state']=x.near.map({True:'local',False:'uncalled'})
x.loc[(~x.near)&(x.d>0),'state']='elsewhere'
print(x.state.value_counts())
k=['family','genus']
y=x[(x.family!='f__')&(x.genus!='g__')].dropna(subset=k)
z=y[y.sp!='s__'].groupby('sp').near.agg(['size','nunique'])
print('repeats',z[z['size']>1])
for label,r in [('ceiling',y),('eligible',y[(y.pass90==1)&~y.sp.isin(z.index[z['nunique']>1])])]:
 a=r.groupby(k).near.apply(mixed)
 b=r[r.set_index(k).index.isin(a[a].index)]
 print(label,len(r),len(a),a.sum(),b.family.nunique(),r.state.value_counts(),b.groupby(k+['state']).size().unstack())
 r.to_csv(label+'.tsv',sep='\t')
assert (r.groupby(k).size()>1).sum()==29 and b.d.gt(0).equals(b.near)
assert (~b.near).sum()==11 and len(r)==169 and len(a)==98 and a.sum()==2
