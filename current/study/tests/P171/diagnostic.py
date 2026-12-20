import pandas as pd,ast
d=pd.read_table('coverage.tsv')
for z,x in d.groupby('split'):
 print('split',z)
 for h in [0,1]:
  def read(c):return x[c+'Sites'].apply(lambda a:pd.Series(list(ast.literal_eval(a)[h]))!='-')
  a,b=read('upstream'),read('ctrl')
  for m in (a,b,a&b):
   print(h,len(m),m.sum().tolist(),(m.sum(axis=1)>=12).sum(),m.sum(axis=1).median())
