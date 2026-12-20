import pandas as pd
d=pd.read_table('matches.tsv')
for c,z in d.groupby('carrier'):
 for label,b in [('any',z),('contig',z.dropna()),('adj',z[z.distance==1]),('slot',z[z.distance==2])]:
  print(c,label,b[['ref','relative','family','order']].nunique().tolist())
