"""Restrict the original gene pairs before scoring the upstream protein."""
from pathlib import Path
import pandas as pd
root = Path(__file__).resolve().parent
a = pd.read_table(root/'neighbours.tsv',keep_default_na=False)
assert a.gene.is_unique and a.pfam.eq('MR_MLE_C,MR_MLE_N').all()
a['hit'] = a.same.eq(1) & a.domains.eq('TPP_enzyme_C,TPP_enzyme_M,TPP_enzyme_N')
x,y = [a[a.focal==i].set_index('genome').sort_index() for i in [1,0]]
assert len(x)==len(y)==373 and x.index.equals(y.index) and x.index.is_unique
exact = (x[['product','cog','ko']]==y[['product','cog','ko']]).all(axis=1)
assert x.hit.sum()==193 and y.hit.sum()==0
for d in [None,20,50,100]:
    use = x.index==y.index if d is None else (x.same.eq(1)&y.same.eq(1)&x.gap.abs().le(d)&y.gap.abs().le(d))
    for label,select in [('all',use),('identical',use & exact)]:
        print(d,label,select.sum(),x.order[select].nunique(),x.hit[select].sum(),y.hit[select].sum())
print(x.loc[exact,'product'].value_counts().head())
# Predict which member has the upstream enzyme using other orders only.
# Keep both rows of every training pair, including pairs with no enzyme.
scores=[]
for order,test in a.groupby('order'):
    train=a[a.order!=order]
    for fields in [['cog','ko','product'],['focal']]:
        freq=train.groupby(fields,as_index=False).hit.mean().rename(columns={'hit':'estimate'})
        pred=test.merge(freq,on=fields,how='left',validate='m:1').fillna({'estimate':train.hit.mean()})
        p=pred.pivot(index='genome',columns='focal',values='estimate')
        diff=(p[1]-p[0])[x.hit.reindex(p.index)]
        if len(diff):
            scores.append([order,fields[0],len(diff),sum(diff>0),sum(diff==0),((diff>0)+0.5*(diff==0)).mean()])
z=pd.DataFrame(scores,columns='order rule total wins ties credit'.split())
print(z.groupby('rule').agg({'order':'size','total':'sum','wins':'sum','ties':'sum','credit':'mean'}))
assert z.groupby('rule').wins.sum().to_dict()=={'cog':179,'focal':193}
assert round(z.query("rule=='cog'").credit.mean(),3)==.956
assert exact.sum()==2
tight=x.same.eq(1)&y.same.eq(1)&x.gap.abs().le(50)&y.gap.abs().le(50)
assert tight.sum()==147 and x.hit[tight].sum()==90
