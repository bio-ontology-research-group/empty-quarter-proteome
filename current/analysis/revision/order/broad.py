import pandas as pd,numpy as np
bad=set(open('../flags/mag_exclusion_union.txt').read().split())
l=pd.concat([z[z.focal_family.str.endswith(('360159_21','360159_20'))] for z in pd.read_table('../../sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz',chunksize=100000)])
l['center']=l.genome+'::'+l.contig+'_'+l.focal_index.astype(str)
l=l.merge(l.loc[l.offset.eq(0),['center','strand']],on='center',suffixes=['','_0'],validate='m:1')
l['pos']=l.offset*np.where(l.strand_0=='+',1,-1)
m=l[l.pos==0].set_index('center')[['genome','family']].copy()
m['flag']=m.genome.isin(bad)
for offset in [-2,-1,1,2]:
 b=l[l.pos.eq(offset)&l.strand.eq(l.strand_0)].set_index('center')
 m[str(offset)]=b.eggnog_og
 m['p'+str(offset)]=b.pfam
m['cu']=m.index.isin(l[l.eggnog_og.isin('COG2217 COG2608 COG2132 COG3667 COG5569'.split())].center)
m['oxidase']=m.index.isin(l[l[['product','desc','pfam','ko']].fillna('').agg(' '.join,axis=1).str.contains(r'cco[NQO]|Fix[NOQ]|COX[12]|K0040[456]|COX[ _]?[12]',case=False)].center)
m.to_csv('results/broad.tsv',sep='\t')
u=m[m.family.str.endswith('_20')]
for a in [u,u[~u.flag]]:
 plus=a['1'].eq('COG3544');minus=a['-1'].eq('COG3544')
 print('cyt',len(a),plus.sum(),minus.sum(),(plus|minus).sum(),(plus & a['2'].eq('COG3544')).sum(),(minus & a['-2'].eq('COG3544')).sum())
z=m[m.family.str.endswith('_21')]
p=pd.read_table('results/loci.tsv').set_index('center')
print('upstream',z['-1'].eq('COG2010').sum(),z['p-1'].str.contains('Cytochrome_CBB3',na=False).sum())
print(z.loc[p[p.pair].index][['flag','oxidase','cu']].sum())
print(z.loc[p[p.pair & p.downCOG].index][['flag','oxidase','cu']].sum())
print(u[u.genome.str.contains('60PRr1__single_SemiBin_87_sub')].to_string())
print(z.loc[p[p.pair & p.downCOG].index].query('not flag').genome.nunique())
print(l[l.genome.str.contains('60PRr1__single_SemiBin_87_sub')][['pos','family','product']].to_string(index=False))
