import pandas as pd,sys
d=pd.read_csv('cases.csv')
print(sys.version,pd.__version__,d.state.value_counts())
w=d.query('state=="ok"')
for a in [w,w.query('quality==1')]:
 print(len(a),a.order.nunique(),a.q.sum(),a.run.sum())
 v=a.query('run==1')
 print(v.order.nunique(),v.binding.sum(),v.groupby(['binding','family']).order.agg(['size','nunique']))
 print(v.groupby(['strand','domains']).size())
 print(a.groupby('order').run.agg(['sum','size']))
 z=[a[a.order!=o].run.mean() for o in a.order.unique()]
 if z:print(min(z),max(z))
