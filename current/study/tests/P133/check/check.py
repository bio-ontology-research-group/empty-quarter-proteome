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
def aggregate(a):
 if any(not len(x) for x in a): return None
 v=np.array([np.log10(1e-6+x).mean(axis=0) for x in a])
 v[:,~np.vstack(a).any(axis=0)]=np.nan
 return v
pilot=[np.array([[9e-6,1,0]]),np.array([[0,1,0]]),np.array([[0,1,0]])]
u=aggregate(pilot)
assert np.allclose(u[0,:2]-u[1,:2],[1,0]) and np.isnan(u[:,2]).all() and aggregate(pilot+[[]]) is None
rows={}
for key,f in s.groupby(['site','trip','extraction_kit','library_kit','instrument_id','run_number','flowcell']):
 v=aggregate([raw[f.loc[f.compartment==k,'sample_index'].values.astype(int)] for k in ['Deep','Surface','RootAdjacent']])
 if v is not None:rows[key]=v
index=pd.MultiIndex.from_tuples(list(rows))
print('batches visits sites',len(rows),len(index.droplevel(list(range(2,7))).unique()),index.get_level_values(0).nunique())
assert index.get_level_values(0).nunique()>=20
def reduce_array(i):
 df=pd.DataFrame([v[i] for v in rows.values()],index=index,columns=names)
 return df.groupby(level=[0,1]).mean().groupby(level=0).mean()
D,S,R=[reduce_array(i) for i in range(3)]
assert D.isna().equals(S.isna()) and D.isna().equals(R.isna())
t=T[T['class'].isin(['VI','absent'])].join(D.count().rename('n')).dropna().query('n>=10')
inf=t[t.groupby('fam').x.transform('nunique')>1]
print('all carriers orders families',len(t),t.x.sum(),t.order.nunique(),t.fam.nunique())
print('informative',len(inf),inf.x.sum(),inf.order.nunique(),inf.fam.nunique())
assert t.x.sum()>=100 and inf.order.nunique()>=10
X=np.column_stack([t[['x','size','contamination','completeness']].values,pd.get_dummies(t.fam,dtype=float)])
Y=np.stack([m[t.index].mean().values for m in [D-S,D-R,S-R]],axis=1)
b,_,rank,_=np.linalg.lstsq(X,Y,rcond=None)
assert rank==X.shape[1] and np.isclose(b[0,0]+b[0,2],b[0,1])
print('DS DR SR',b[0].tolist())
assert t.groupby('fam').order.nunique().max()==1
cov=t[['x','size','contamination','completeness']]
A=(cov-cov.groupby(t.fam).transform('mean')).to_numpy()
order=t.order.astype('category').cat.codes.to_numpy()
nord=t.order.nunique()
nsite=len(D)
observed=D[t.index].notna().values
Y=np.stack([m[t.index].fillna(0).values for m in [D-S,D-R,S-R]])
def fit(ws,wo):
 counts=ws@observed
 if min(counts)==0:return None
 w=wo[order]
 Z=((ws@Y)/counts).T
 B=A.T*w
 if np.linalg.matrix_rank(B@A)<4:return None
 return np.linalg.solve(B@A,B@Z)[0]
assert np.allclose(fit(np.ones(nsite),np.ones(nord)),b[0])
for l in [nsite,nord]:
 samples=np.stack([fit(np.ones(nsite)-int(l==nsite)*(np.arange(nsite)==i),np.ones(nord)-int(l==nord)*(np.arange(nord)==i)) for i in range(l)])
 print('leave one out',l,samples.min(0),samples.max(0))
rng=np.random.default_rng(133)
def weights(n):
 return np.bincount(rng.choice(n,n),minlength=n)
valid=[]; rejected=0
while len(valid)<2000:
 v=fit(weights(nsite),weights(nord))
 if v is None:
  rejected+=1
  assert rejected<=105
 else:valid.append(v)
print('rejected',rejected,'intervals',np.quantile(valid,[.025,.975],axis=0))
