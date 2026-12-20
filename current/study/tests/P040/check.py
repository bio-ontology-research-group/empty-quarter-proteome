import pandas as pd
w=pd.read_table('windows')
x=w[w.offset.abs().eq(1)&w.pfam.eq('PhyH')].drop_duplicates('gene')
print(len(x),x['product'].str.lower().isin(['ectoine dioxygenase','ectoine hydroxylase']).sum(),x.ko.value_counts())
