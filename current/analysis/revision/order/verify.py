import pandas as pd,numpy as np
from pathlib import Path
w=pd.read_table('results/two.tsv');p=pd.read_table('results/loci.tsv')
a=w[w.family.str.endswith('_21')].merge(w[w.family.str.endswith('_20')],on='mag')
a['same']=a.gene_x.str.rsplit('_',n=1).str[0]==a.gene_y.str.rsplit('_',n=1).str[0]
a['adj']=a.same & (a.strand_x==a.strand_y) & ((a.k_x-a.k_y)==np.where(a.strand_x,1,-1))
assert set(a[a.adj].gene_x)==set(p[p.pair].center) and a.mag.nunique()==32 and a[a.same].mag.nunique()==31
for rank in ['tax','genus']:
 q=p[p[rank].str.len()>3].groupby([rank,'pair']).third.mean().unstack().dropna()
 print(rank,len(q),(q[True]>q[False]).sum(),(q[True]<q[False]).sum())
assert len(p)==251 and sum(p.third&p.pair)==16 and sum(p.third&~p.pair)==7
z=pd.read_parquet('raw/both.parquet')
z['pair']=z.x.astype('int64')*200000+z.y
n=z.groupby(['pair',z.dir>=0]).size().unstack()
assert n.min().min()>=10 and len(n)==27375 and not z.duplicated(['pair','m']).any()
f='../../sorting_draft/inputs/'
tax=pd.read_table(f+'taxonomy_r232.tsv').rename(columns={'genome':'mag'})
tax=tax[~tax.mag.isin(open(f+'excluded_genomes.txt').read().split())].reset_index(drop=True)
tax['cl']=tax.canonical_gtdb_r232_classification.str.split(';').str[4]
tax=tax.join(pd.read_table(f+'genome_traits.tsv').set_index('mag')[['n_contigs','gc_pct','coding_density','size_bp']],on='mag')
tax[['n_contigs','size_bp']]=np.log(tax[['n_contigs','size_bp']])
cols=['n_contigs','gc_pct','coding_density','size_bp','checkm_completeness','contamination','depth']
for k in ['RS','RD','DS','km']:
 b=pd.read_table('results/primary_'+k+'.tsv.gz')
 b['pair']=b.x*200000+b.y
 comp=z[z.pair.isin(b.pair)]
 def data(split):
  t=pd.read_table('../flags/'+split+'/q4_species_pref.tsv').set_index('mag')
  g=tax.assign(depth=tax.mag.map(t[k+'_all_n'+('site' if k=='km' else '')]),value=tax.mag.map(t[k+'_all']))
  g=g[(g.depth>=10)&(g.cl.str.len()>3)].dropna(subset=cols+['value'])
  d=comp.join(g,on='m',how='inner')
  v=d.groupby(['cl','pair',d.dir.ge(0)])[cols+['value']].mean()
  return g,v.xs(True,level=2).subtract(v.xs(False,level=2)).dropna()
 g,train=data('odd');_,test=data('even')
 dm=g[cols+['value']]-g.groupby('cl')[cols+['value']].transform('mean')
 for cl,u in b.groupby('cl'):
  m=dm[g.cl!=cl]
  coef=np.linalg.lstsq(m[cols],m.value,rcond=None)[0]
  def residual(t):return t.value-t[cols].values@coef
  obs=residual(test.loc[cl]).loc[u.pair]
  pred=residual(train.drop(cl,errors='ignore')).groupby('pair').mean().loc[u.pair]
  assert np.allclose(obs,u.null) and np.allclose(pred,u['shift'])
 print(k,len(b),'checked')
for file in Path('results').glob('*_*.tsv.gz'):
 if file.name=='fitness_terms.tsv.gz':continue
 b=pd.read_table(file)
 assert (b.nt>=3).all() and (b.n1>0).all() and (b.n0>0).all()
 assert np.allclose(b.null-b.weight*b['shift'],b.scaled)
import csv,gzip
by={}
with gzip.open('../../sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for row in csv.DictReader(f,delimiter='\t'):
  if row['focal_family'].endswith('360159_21'):
   by.setdefault((row['genome'],row['contig'],int(row['focal_index'])),{})[int(row['index'])]=row
for i in p.itertuples():
 gene,k=i.center.rsplit('_',1);k=int(k)
 g=by[i.genome,gene.split('::')[1],k]
 d=1 if g[k]['strand']=='+' else -1
 h=g[k+d]
 assert i.downCOG==(h['strand']==g[k]['strand'] and h['eggnog_og']=='COG3544')
 if i.downCOG:assert g[k]['eggnog_og']=='COG3544' and h['family']!=g[k]['family']
print(p.groupby(['pair','downCOG']).agg({'center':'size','genome':'nunique','tax':'nunique'}))
