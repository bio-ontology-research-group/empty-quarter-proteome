import pandas as pd
p=pd.read_table('panel.tsv').set_index('family')
m=pd.read_table('map.tsv',names=['family','gene','complete','length'])
m=m[m.family.isin(p.index)].copy()
m['genome']=m.gene.str.split('::').str[0]
assert m.gene.is_unique and (m.groupby('family').size()==p.members.sort_index()).all()
prod=pd.read_table('../../../analysis/revision/products/evidence/master_products.tsv.gz',usecols=['family','gene','product'])
m=m.merge(prod.drop_duplicates(),how='left',on=['gene','family'],validate='1:1')
m['direct']=m['product'].str.contains('DUF948',na=False)
d=pd.DataFrame([l.split() for l in open('all.dom') if not l.startswith('#')])[[0,7,13]]
d.columns=['gene','seq','domain']
m=m.merge(d.astype({'seq':float,'domain':float}).groupby('gene').max(),on='gene',how='left')
m['label']=m.family.map(p.desc.str.contains('DUF948'))
m['passGA']=(m.seq>=37.2)&(m.domain>=37.2)
m.to_csv('labels.tsv',sep='\t',index=False)
for group in ['label','family','direct']:
 t=m.groupby(group).agg(genes=('gene','size'),genomes=('genome','nunique'),complete=('complete','sum'),direct=('direct','sum'),score=('seq','max'),domain=('domain','max'),passed=('passGA','sum'))
 print(t.to_string())
print(m[m.label & m.complete.eq(1)].seq.max())
