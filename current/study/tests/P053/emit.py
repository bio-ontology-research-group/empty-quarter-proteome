from diagnostic import *
x=pd.read_csv('results.csv').query('limit==0.9')
assert x['align'].eq(1).all()
scores=x.groupby('order')[['length','comp','joint','chance']].mean().mean()
out=dict(wins=len(x),orders=x.order.nunique(),total=len(v),common=sum(v.f&(v.family_n==common)),other=sum(~v.f&(v.family_n==common)),alternatives=sum(~v.f))
out['family']='%.1f'%(100*pd.Series(wins,index=sorted(v.g.unique())).groupby(D.groupby('g').order.first()).mean().mean())
out.update({k:'%.1f'% (100*s) for k,s in scores.items()})
with open('../../draft/revision/partner.tex','w') as f:
 for k,s in out.items():print(r'\newcommand{\partner%s}{%s}'%(k,s),file=f)
