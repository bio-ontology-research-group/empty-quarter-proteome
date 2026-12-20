import pandas as pd
def dist(a,b):
 if a[2]!=b[2]:return None
 return max(a[0],b[0])-min(a[1],b[1])-1
assert dist((31,60,'-'),(1,30,'-'))==0 and dist((1,30,'+'),(29,58,'+'))==-2
assert dist((1,30,'-'),(31,60,'+')) is None
w=pd.read_csv('../../P058/window.gz',sep='\t',usecols=[0,1,2,3,4,5,7,11,14],header=None,quoting=3,keep_default_na=False)
w.columns='g c i s e strand f cog pf'.split()
w=w.set_index(['g','c','i']).sort_index()
t=pd.read_csv('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',sep='\t',index_col=0)
a=w.loc[w.f=='V45PRr1__self_SemiBin_488::V45PRr1_161295_16']
a=a[~a.index.get_level_values(0).duplicated(keep=False)]
res=[]
for (g,c,i),x in a.iterrows():
 if x.cog!='COG0659' or x.pf!='STAS,Sulfate_transp':continue
 if any((g,c,j) not in w.index for j in range(i-2,i+3)):continue
 o=t.loc[g,'canonical_gtdb_r232_classification'].split(';')[3]
 if len(o)<=3:continue
 y=w.loc[g,c,i+{'-':-1,'+':1}[x.strand]]
 d=dist((x.s,x.e,x.strand),(y.s,y.e,y.strand))
 if d is None or any((r.e-r.s+1)%3 for r in (x,y)):continue
 if y.pf in ('','-') or ('Usp' in y.pf.split(',') and y.pf!='Usp'):continue
 if not res:print(g,x.s,x.e,y.s,y.e,d)
 res.append((g,o,y.pf=='Usp',d,y.e-y.s+1))
r=pd.DataFrame(res,columns=['genome','order','usp','gap','length'])
r.to_csv('cases.tsv',sep='\t',index=False)
for name,h in [('main',r),('nonneg',r[r.gap>=0]),('length',r[r.length.between(450,1350)])]:
 q=h.groupby(['order','usp']).gap
 b=q.median().unstack().dropna()
 k=q.size().unstack().loc[b.index].sum()
 print(name,len(h),len(b),k.tolist())
 if name=='main' and (len(b)<10 or k.min()<30):break
 if len(b)<6:continue
 z=b[False]-b[True]
 l=[z.drop(i).median() for i in z.index]
 print(z.median(),sum(z>0),min(l),max(l))
 b.assign(delta=z).to_csv(name+'.tsv',sep='\t')
