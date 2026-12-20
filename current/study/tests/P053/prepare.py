from elig import b,t
import pandas as pd
d=pd.read_table('../P052/copies.tsv')
d=d[d.g.isin(b.index)&(d.hit==1)].copy()
assert d.gene_n.is_unique and len(d)==216
d.family_n.drop_duplicates().to_csv('ids',header=False,index=False)
d['order']=d.g.map(t)
d[['g','order','gene_n','f']].to_csv('targets',sep='\t',index=False)
