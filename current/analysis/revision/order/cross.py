import pandas as pd,numpy as np
p=pd.read_table('../annotations/marker_annotation_evidence.tsv')
a=pd.read_table('../products/evidence/master_products.tsv.gz')
c=pd.read_table('../../literature/novelty/cog-24.def.tab',encoding='latin1',header=None,quoting=3).set_index(0)
a=a.merge(p[['family','release_unassigned','stable','members']],on='family',validate='m:1')
assert a.gene.is_unique and a.groupby('family').size().eq(p.set_index('family').members).all()
a['new']=a.eggnog_og.map(c[1])
a['assigned']=a.new.notna() & a.new.ne('S')
a['changed']=a.assigned & a.cog.isin(['S','-'])
x=a.groupby('family').agg(n=('gene','size'),covered=('new','count'),informative=('assigned','sum'),updated=('changed','sum'),group=('eggnog_og',lambda x:x.value_counts().index[0]))
x['majority']=x.informative>x.n/2
x=x.join(p.set_index('family')[['stable','release_unassigned']])
x.to_csv('results/cog_markers.tsv',sep='\t')
for z in [x,x[x.release_unassigned],x[x.release_unassigned & x.stable]]:
 print(len(z),sum(z.covered>0),sum(z.informative>0),sum(z.updated>0),sum(z.majority))
print(x[x.release_unassigned&x.majority].group.value_counts().head(15))
