import pandas as pd,gzip
b='../../../analysis/'
p=pd.read_table('../P123/local.tsv')
keys={x.encode() for x in p.other}
with gzip.open(b+'revision/order/raw/cluster.gz') as f:
 m=pd.DataFrame([x.decode().split() for x in f if x.split(b'\t',1)[0] in keys],columns=['other','gene'])
assert m.gene.is_unique and len(m)==63 and len(keys)==27
t=pd.read_table(b+'sorting_draft/inputs/taxonomy_r232.tsv')
m['genome']=m.gene.str.split('::').str[0]
m=m.merge(t,validate='m:1',how='left')
m['tax']=m.canonical_gtdb_r232_classification.str.split(';').str[4]
assert m.tax.notna().all()
a=m[~m.gene.isin(p.downID)].merge(p,on=['tax','other'])
a=a[a.genome_x!=a.genome_y]
print(len(m),len(a),a.tax.unique(),a.other.nunique())
assert len(a)==5 and a.tax.nunique()==3
