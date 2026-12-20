import pandas as pd,sys
x=pd.read_csv(sys.argv[1])
m=x[x.focal==1].merge(x[x.focal==0],on=['g','order','hq'])
assert m.g.nunique()>=50 and m.order.nunique()>=15
for key,v in [('all',m),('hq',m[m.hq]),('length',m[(m.bl_y/m.bl_x).between(.8,1.2)&(m.pl_y/m.pl_x).between(.8,1.2)]),('KO',m[(m.ko_x!='-')&(m.ko_x==m.ko_y)])]:
 t=v.groupby(['order','g'])[['two_x','two_y']].mean()
 a=t.groupby('order').mean()
 d=a.two_x-a.two_y
 j=(d.sum()-d)/(len(d)-1)
 print(key,len(v),len(t),len(a),t.two_x.sum(),v.two_y.sum(),a.mean().tolist(),d.mean(),d.min(),d.max(),j.min(),j.max())
 if key=='all':
  print(a.assign(n=t.groupby('order').size()))
  print(v.groupby(['ko_x','ko_y']).size())
