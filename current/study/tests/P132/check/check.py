from pathlib import Path
import numpy as np,pandas as pd,scipy,ast,sys,gzip
from scipy import sparse
from Bio import SeqIO
print(sys.version,pd.__version__,np.__version__,scipy.__version__)
r=Path('../analysis')
d=r/'sorting_draft/inputs'
def read(s):return pd.read_table(d/(s+'.tsv'),low_memory=False)
def classify(n,aa):
 if not n:return 'absent'
 if n>1:return 'multi'
 if aa in {'V','I'}:return 'VI'
 return {None:'partial','-':'unknown'}.get(aa,'other')
assert [classify(*a) for a in [(1,'V'),(1,None),(1,'A'),(2,'I'),(1,'-')]]==['VI','partial','other','multi','unknown']
p=Path('tests/P046')
ids=pd.read_csv(p/'ids',sep=r'\s+',names=['genome','gene'])
counts=ids.genome.value_counts()
assert ids.gene.nunique()==len(ids)==996 and len(counts)==718
with gzip.open(d/'og_by_species.tsv.gz','rt') as f:
 assert set(next(x for x in f if x.startswith('58Sr1__single_SemiBin_123::58Sr1_980504_63\t')).strip().split('\t')[2].split(','))==set(counts.index)
aa={}
msa={x.id:str(x.seq).upper() for x in SeqIO.parse(p/'all.aln','fasta')}
for i in [-1,0,1]:
 for t in pd.read_table(p/f'{i}.tsv',keep_default_na=False).itertuples():
  if t.pair=='?':continue
  seq=msa[t.gene]
  ix=len(seq[:524].replace('-',''))
  good=all(a>=150 and b>=250 and c==ix and e>=4 for a,b,_,c,_,e in ast.literal_eval(t.maps))
  aa[t.gene]=seq[524] if good else '-'
assert aa==dict(pd.read_table('tests/P131/results.tsv',keep_default_na=False).set_index('gene').aa)
cls={g:classify(counts[g],aa.get(k)) for g,k in ids.values}
assert list(cls.values()).count('VI')==388
print('roster',pd.Series(cls).value_counts())
T=read('genome_traits').set_index('mag')[['size_bp','completeness','contamination']].drop(index=(d/'excluded_genomes.txt').read_text().split(),errors='ignore')
tax=read('taxonomy_r232').set_index('genome').iloc[:,-1].str.split(';')
T['order']=tax.str[3]
T['fam']=tax.map(lambda x:next(k for k in x[:5][::-1] if k[3:] not in ('NA','')))
T['class']=T.index.map(cls).fillna('absent')
T['x']=T['class'].ne('absent').astype(float)
T['size']=np.log10(T.size_bp/T.completeness)
P=read('q4_species_pref').set_index('mag')
orig=P.RD_all.where(P.RD_all_n>=10)
raw=sparse.load_npz(d/'sample_by_mag_coverm_relative_abundance.npz').toarray().astype(float)
names=read('mag_index').sort_values('mag_index').mag_id
s=read('design').query('included')
B=read('library_batches').query('assay=="shotgun" and not is_control').drop_duplicates('library_id',keep=False)
s=s.merge(B[['library_id','extraction_kit','library_kit','instrument_id','run_number','flowcell']],left_on='sample_id',right_on='library_id',suffixes=('_d',''))
rows={}
for key,f in s.groupby(['site','trip','extraction_kit','library_kit','instrument_id','run_number','flowcell']):
 a,b=[raw[f.loc[f.compartment==k,'sample_index'].values.astype(int)] for k in ['RootAdjacent','Deep']]
 if len(a)*len(b):
  y=np.log10(a+1e-6).mean(0)-np.log10(b+1e-6).mean(0)
  y[(a.sum(0)+b.sum(0))==0]=np.nan
  rows[key]=y
site=pd.DataFrame.from_dict(rows,orient='index',columns=names).T
site.columns=pd.MultiIndex.from_tuples(site.columns)
sites=site.T.groupby(level=[0,1]).mean().groupby(level=0).mean()
batch=sites.mean().where(sites.count()>=10)
print(len(rows),len(sites))
cols=['x','completeness','contamination','size']
def regression(t):
 X=np.column_stack([t[cols].values,pd.get_dummies(t.fam,dtype=float).values])
 b,err,rank,_=np.linalg.lstsq(X,t.y.values,rcond=None)
 return b[0],b[0]/np.sqrt(err.item()/(len(t)-rank)*np.linalg.inv(X.T@X)[0,0])
sets=[]
for y,expected in [(orig,-8.215),(batch,-7.771355)]:
 t=T.join(y.rename('y')).dropna()
 b,stat=regression(t)
 print('full',len(t),b,stat,t['class'].value_counts())
 assert abs(stat-expected)<.001
 keep=t['class'].isin(['absent','VI'])
 u=t[keep]
 assert t.groupby('fam').order.nunique().max()==1
 inf=u[u.groupby('fam').x.transform('nunique')>1]
 print('informative orders',inf.order.nunique(),'families',inf.fam.nunique(),'carriers',inf.x.sum())
 assert u.x.sum()>=100 and (~keep).sum()>=30 and inf.order.nunique()>=10
 sets.append((u,b))
for u,b in sets:
 val,_=regression(u)
 print('restricted',len(u),val,val/b)
 m=[]
 for k,v in u.groupby('order'):
  z=v[cols+['y']]
  w=z-z.groupby(v.fam).transform('mean')
  m.append(w.values.T@w.values)
 m=np.array(m)
 def solve(g):return np.linalg.solve(g[:4,:4],g[:4,4])[0]
 assert abs(solve(m.sum(0))-val)<1e-10
 rng=np.random.default_rng(132)
 bs=[solve(m[rng.choice(len(m),len(m))].sum(0)) for _ in range(2000)]
 loo=[solve(m.sum(0)-g) for g in m]
 print('groups',len(m),'bootstrap',np.quantile(bs,[.025,.975]),'leave out',min(loo),max(loo))
length={g:len(msa[k].replace('-','')) for g,k in ids.values if k in aa}
for y in [orig,batch]:
 t=T.join(y.rename('y')).dropna()
 t=t[t['class'].isin(['absent','VI','other'])].copy()
 t['length']=t.index.map(length)
 c=t[t.x==1]
 med=c.length.median()
 cells=[(g.index,g['class'].eq('VI').sum()) for _,g in c.groupby(['fam',c.completeness>=90,c.length>med]) if g['class'].nunique()>1]
 print('thinning median',med,'movable',sum(len(g) for g,n in cells))
 fixed=t['class'].ne('other').values
 cells=[(t.index.get_indexer(g),n) for g,n in cells]
 Z=t[cols+['y']].values
 f=pd.factorize(t.fam)[0]
 def draw():
  keep=fixed.copy()
  for g,n in cells:
   keep[g]=False
   keep[rng.choice(g,n,replace=False)]=True
  mat=Z[keep]
  q=f[keep]
  totals=np.zeros((f.max()+1,5))
  np.add.at(totals,q,mat)
  return solve(mat.T@mat-totals.T@(totals/np.maximum(np.bincount(q,minlength=len(totals)),1)[:,None]))
 print('thinning',np.quantile([draw() for _ in range(1000)],[.025,.5,.975]))
