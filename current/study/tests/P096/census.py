import pandas as pd,sys,ast
print(sys.version,pd.__version__)
def mixed(x):return len(x.g.unique())>1 and x.hit.nunique()==2
assert not mixed(pd.DataFrame(dict(g=['a','b'],hit=[1,1])))
assert not mixed(pd.DataFrame(dict(g=['a','a'],hit=[1,0])))
p='../../../analysis/sorting_draft/inputs/'
t=pd.read_table(p+'taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';',expand=True)
t=t[[4,5,6]].set_axis(['fam','gen','sp'],axis=1)
assert t.index.is_unique
x=pd.read_table('../P058/copies.tsv').query('f == True').join(t,on='g')
assert (len(x),x.g.nunique(),x.hit.sum(),x.anystrand.sum())==(1137,1065,321,326)
assert x.sp.notna().all()
sp=x.drop_duplicates('g').sp
repeat=set(sp[sp.duplicated()])-{'s__'}
print('repeat',len(repeat))
x['one']=~x.g.duplicated(False)
x['pass90']=~x.g.isin(open(p+'excl_pass90.txt').read().split())
x['assigned']=(x.fam!='f__')&(x.gen!='g__')
x['unique']=~x.sp.isin(repeat)
pf=x.next.fillna('None').map(lambda s:(ast.literal_eval(s) or ('','-'))[1])
x['known']=x.hit.eq(1)|((pf!='-')&~pf.str.contains('Usp'))
for v in ['assigned','one','strict','full','known','unique','pass90']:
 x=x[x[v]]
 b=[(f,g,len(y),y.hit.sum()) for (f,g),y in x.groupby(['fam','gen']) if mixed(y)]
 print(v,len(x),x.g.nunique(),x.hit.sum(),x.gen.nunique(),len(b),len(set(i[0] for i in b)))
print(b)
x.to_csv('eligible.tsv',sep='\t',index=False)
