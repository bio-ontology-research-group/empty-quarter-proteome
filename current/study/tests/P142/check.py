import pandas as pd
from Bio import SeqIO
x=pd.read_table('../P036/calls.tsv').query("label=='M33' and complete==1 and mapped==1 and rev==0").dropna(subset=['order']).set_index('id')
for f in ['pairs','extra']:x=x.drop(pd.read_table('../P141/'+f+'.tsv').gene,errors='ignore')
seq=SeqIO.to_dict(SeqIO.parse('../P036/all.fa','fasta'))
x['key']=[''.join(str(seq[i].seq[int(s[:-5])+3]) for s in v.split(',')) for i,v in x.sites.items()]
a=pd.crosstab(x.order,x.key)
print(a.sum(),a[(a.DE>0)&(a.GE>0)])
assert (a.DE.sum(),a.GE.sum(),((a.DE>0)&(a.GE>0)).sum())==(20,153,4)
