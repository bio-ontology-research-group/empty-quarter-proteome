import pandas as pd
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
p='../../../analysis/sorting_draft/'
w=pd.read_table(p+'results/shortlist/shortlist_loci_genes.tsv.gz',low_memory=False)
d=pd.read_table('../P083/results.tsv')
z=w[w.offset==0]
b=d.family_c.unique().item()
s=d[d.both==True]
x=s[(s.genome.map(z[z.focal_family==b].genome.value_counts())==1)&~s.genome.isin(z[z.focal_family==a].genome)&(s.order.str.len()>3)].copy()
print(len(s),len(x),x.order.nunique())
x['offset']=2*x.offset
y=x.merge(w[w.focal_family==b],on=['genome','contig','strand','offset','focal_index'],validate='1:1')
print(len(y),y.order.nunique())
assert all(y['index']==y.focal_index+y.offset)
print(y.iloc[0][['gene','gene_n','gene_c','strand']])
y[['genome','order','gene','gene_n','gene_c','family_n','start','end','strand']].to_csv('targets',sep='\t',index=False)
print(*sorted(y.genome),sep='\n',file=open('ids','w'))
