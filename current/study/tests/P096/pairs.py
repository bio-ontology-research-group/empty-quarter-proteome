import pandas as pd
p='../../../analysis/sorting_draft/inputs/'
x=pd.read_table('eligible.tsv')
q=pd.read_table(p+'mag_index.tsv',index_col=1)
assert set(q.quality_tier)=={'HQ','MQ'} and x.hq.equals(x.g.map(q.quality_tier).eq('HQ'))
y=x[x.hit==1].merge(x[x.hit==0],on=['fam','gen'])
for k in ['all','tier','length']:
 if k=='tier':y=y[y.hq_x==y.hq_y]
 if k=='length':y=y[y[['length_x','length_y']].min(axis=1)>=.9*y[['length_x','length_y']].max(axis=1)]
 print(k,len(y),y.gen.nunique(),y.fam.nunique())
y[['gen','fam','gene_x','gene_y']].to_csv('pairs.tsv',sep='\t',index=False)
