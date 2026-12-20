import pandas as pd
a=pd.read_table('../P052/copies.tsv',usecols=['g','hit','f'])
b=a[a.hit==1].groupby(['g','f']).size().unstack().dropna()
t=pd.read_table('../P050/audit.tsv').groupby('genome').order.first()
print(b.groupby(t).agg(['size','sum']),len(b))
