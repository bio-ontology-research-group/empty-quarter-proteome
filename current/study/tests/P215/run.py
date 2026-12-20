import pandas as pd,sys
print(sys.version,pd.__version__)
t=pd.read_csv('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',sep='\t',index_col=0)
d=pd.read_csv('../P210/loci',sep='\t')
d=d[d.focal_family.str.endswith('::F27Dr1_263647_7')].copy()
d['key']=list(zip(d.genome,d.contig,d.focal_index))
assert (d['index']==d.focal_index+d.offset).all()
f=d[d.offset==0].copy()
assert f.key.is_unique and set(f.strand)==set('+-')
f['bp']=f.end-f.start+1
assert f.bp.min()>0
f['order']=f.genome.map(t.iloc[:,-1].str.split(';').str[3])
f['single']=~f.genome.duplicated(False)
f['M']=f.key.isin(d.loc[(d.offset.abs()==1)&d.family.str.endswith('::V30PRr1_1521815_49'),'key'])
for i in [-1,1]:
 a=d[d.offset==i].set_index('key')
 assert ((a.start-f.set_index('key').start).dropna()*i>=0).all()
for j,name in [(1,'down'),(-1,'up')]:
 f[name]=False
 for i,s in [(1,'+'),(-1,'-')]:
  f.loc[f.strand==s,name]=~f.key.isin(d.loc[d.offset==j*i,'key'])
print(f.iloc[0][['gene','strand','up','down','bp']])
assert len(f)==847 and f.M.sum()==38
for z in [f,f[f.M]]:
 print(z.groupby('pfam').agg({'bp':['size','min','median','max'],'down':'sum','up':'sum'}))
f.to_csv('calls.tsv',sep='\t',index=False)
p='FAD-oxidase_C,FAD_binding_4,Fer4_8'
z=f[f.single & f.order.str.len().gt(3)]
def test(a):
 g=a.groupby('pfam').agg({'bp':'median','down':'mean','up':'mean'})
 if not {p,'CCG,'+p}<=set(g.index):return
 x,y=g.loc[p],g.loc['CCG,'+p]
 return [x.bp/y.bp,x.down-y.down,x.down-y.down-x.up+y.up]
r=pd.DataFrame({o:test(a) for o,a in z.groupby('order') if test(a)}).T
print(r)
print('median',r.median(),'joint',((r[0]<=.8)&(r[1]>=.3)&(r[2]>=.2)).sum())
print(pd.DataFrame([r.drop(i).median() for i in r.index]).agg(['min','max']))
