import pandas as pd,numpy as np
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
read=pd.read_table
f='../../sorting_draft/'
a=read('../profiles/results/joint_member_evidence.tsv.gz')
c=read('../../literature/novelty/cog-24.def.tab',encoding='latin1',header=None,quoting=3).set_index(0)
r=read('../rank/ranked.tsv').drop_duplicates('family')
a=a.merge(r[['family','priority','release_unassigned']],validate='m:1')
a['new']=a.eggnog_og.map(c[1]);a['name']=a.eggnog_og.map(c[2])
v=a.groupby(['family','priority','release_unassigned','eggnog_og','cog','new','name'],dropna=False).size().rename('copies').reset_index()
v.to_csv('results/cog.tsv',sep='\t',index=False)
print(v[v.priority & v.release_unassigned].sort_values('copies',ascending=False).head(16).to_string(index=False))
l=pd.concat([z[z.focal_family.str.endswith('360159_21')] for z in read(f+'results/shortlist/shortlist_loci_genes.tsv.gz',chunksize=100000)])
l['center']=l.genome+'::'+l.contig+'_'+l.focal_index.astype(str)
l=l.merge(l.loc[l.offset.eq(0),['center','strand']],on='center',suffixes=['','_0'],validate='m:1')
l['pos']=l.offset*np.where(l.strand_0=='+',1,-1)
m=l[l.pos.eq(0)].set_index('center')[['genome','strand']]
same=l.strand.eq(l.strand_0)
u=l[l.pos.eq(-1) & same & l.family.str.endswith('360159_20')];d=l[l.pos.eq(1)&same & l['product'].str.contains('DUF6692',na=False)]
m['flanks']=m.index.isin(l[l.pos.eq(-1)].center)&m.index.isin(l[l.pos.eq(1)].center)
m['pair']=m.index.isin(u.center);m['third']=m.index.isin(d.center)
m['next']=d.set_index('center').gene
seq=SeqIO.to_dict(SeqIO.parse('raw/local.faa','fasta'))
assert set(seq)==set(l.gene)
al=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
for i,g in m.next.dropna().items():
 h=al.align(str(seq[i].seq).strip('*'),str(seq[g].seq).strip('*'))[0]
 m.loc[i,'identity']=h.counts().identities/h.length
m=m[m.flanks].copy()
print(m.groupby(['pair','third']).agg({'genome':['size','nunique'],'identity':['min','median','max']}))
t=read(f+'inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';')
m['tax']=m.genome.map(t.str[4]);m['genus']=m.genome.map(t.str[5]);m['phylum']=m.genome.map(t.str[1])
print(m[m.pair&m.third].groupby('phylum').tax.nunique())
print(d[d.center.isin(m.index)].groupby(['eggnog_og','pfam']).size())
for flag,regex in [('metal',r'copper|copA\b|copZ\b|Cu\(I|Cu\+|Cu[-_]ATP'),('resp',r'oxidase|respiratory|Cco[NOPQ]\b')]:
 z=l[~l.pos.isin([-1,0,1]) & l.center.isin(m.index)]
 hit=z[z[['product','pfam','desc']].fillna('').agg(' '.join,axis=1).str.contains(regex,case=False)]
 m[flag]=m.index.isin(hit.center)
 print(flag,m.groupby(['pair','third'])[flag].sum(),hit['product'].value_counts().head())
m.to_csv('results/loci.tsv',sep='\t')
g=m.groupby(['genome','tax','genus']).agg(pair=('pair','max'),triple=('third',lambda x:(x&m.loc[x.index,'pair']).any())).reset_index()
for k in ['odd','even']:
 y=read('../flags/'+k+'/q4_species_pref.tsv').set_index('mag')
 g[k]=g.genome.map(y.km_all.where(y.km_all_nsite.ge(10)))
 for tax in ['tax','genus']:
  for subset,flag in [(g,'pair'),(g[g.pair],'triple')]:
   w=subset[subset[tax].str.len()>3].groupby([tax,flag])[k].mean().unstack().dropna()
   delta=w[True]-w[False]
   print(k,tax,flag,len(w),delta.gt(0).sum(),delta.median())
g.to_csv('results/carriers.tsv',sep='\t',index=False)
h=l[(l.pos==1)&same & l.eggnog_og.eq('COG3544')&l.center.isin(m.index)]
print('all downstream COG3544',h.groupby([h.center.isin(u.center),'product']).size())
m['downCOG']=m.index.isin(h.center)
m['focalCOG']=m.index.isin(l[l.pos.eq(0)&l.eggnog_og.eq('COG3544')].center)
m['downID']=h.set_index('center').gene
m['other']=h.set_index('center').family
m['same_as_focal']=m.other.str.endswith('360159_21',na=False)
m['bothCOG']=m.downCOG&m.focalCOG
for i,gene in m.downID.dropna().items():
 h1=al.align(str(seq[i].seq).strip('*'),str(seq[gene].seq).strip('*'))[0]
 m.loc[i,'idCOG']=h1.counts().identities/h1.length
print(m.groupby(['pair','downCOG']).agg({'genome':'nunique','tax':'nunique','same_as_focal':'sum','bothCOG':'sum','other':'nunique','idCOG':['min','median','max']}).to_string())
print('pfam',h.groupby([h.center.isin(u.center),'pfam']).size())
for rank in ['tax','genus']:
 q=m[m[rank].str.len()>3].groupby([rank,'pair']).downCOG.mean().unstack().dropna()
 print(rank,len(q),(q[True]>q[False]).sum(),(q[True]<q[False]).sum())
print(m.groupby(['pair','downCOG']).metal.sum())
m.to_csv('results/loci.tsv',sep='\t')
