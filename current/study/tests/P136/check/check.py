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
def contrast(d,r):
 def pos(a):
  return np.ma.log10(np.ma.masked_less_equal(a,0)).mean(axis=0).filled(np.nan)
 return pos(d)-pos(r)
assert np.allclose(contrast(np.array([[0,1,1,0],[1,0,.01,.1]]),np.array([[1,0,.01,.1]])),[0,np.nan,1,0],equal_nan=True)
assert np.isnan(contrast(np.zeros((1,1)),np.ones((1,1)))[0])
u=aggregate(pilot)
assert np.allclose(u[0,:2]-u[1,:2],[1,0]) and np.isnan(u[:,2]).all() and aggregate(pilot+[[]]) is None
positives={}
rows={}
for key,f in s.groupby(['site','trip','extraction_kit','library_kit','instrument_id','run_number','flowcell']):
 if all(k in set(f.compartment) for k in ["Deep","Surface","RootAdjacent"]): positives[key]=contrast(*[raw[f.loc[f.compartment==k,"sample_index"].values.astype(int)] for k in ["Deep","RootAdjacent"]])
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
panel=pd.read_table("tests/P133/panel.tsv").set_index("mag")
assert set(panel.index)==set(t.index) and (panel.x==t.loc[panel.index,'x']).all()
t=t.assign(fam=tax.str[4].reindex(t.index))
for k in ['fam','order']:
 t=t[~t[k].str[3:].isin(['NA',''])]
assert t.groupby('fam').order.nunique().max()==1
assert rows.keys()==positives.keys() and len(rows)==30
pieces=[]
for i,(key,v) in enumerate(rows.items()):
 frame=t.join(pd.DataFrame({'dr':v[0]-v[2],'pos':positives[key]},index=names)).dropna(subset=['dr'])
 pieces.append(frame.assign(site=key[0],triplet=i))
def cells(f,cols):
 f=f[f.groupby(['triplet','fam']).x.transform('nunique')==2]
 m=f.groupby(['site','triplet','order','fam','x'])[cols].mean()
 a=(m.xs(1,level='x')-m.xs(0,level='x')).reset_index()
 print('species/set',len(f),'distinct species',f.groupby('x').apply(lambda z:z.index.nunique()),'cells',len(a),a.nunique())
 assert a.site.nunique()>=15 and a.order.nunique()>=15 and f[f.x==1].index.nunique()>=60
 return a
controls=['size','contamination','completeness']
allrows=pd.concat(pieces)
old=cells(allrows,controls+['dr'])
a=cells(allrows.dropna(),controls+['dr','pos'])
for table,endpoint in [(old,'dr'),(a,'dr'),(a,'pos')]:
 X=np.column_stack((np.ones(len(table)),table[controls]))
 y=table[endpoint].to_numpy()
 b=np.linalg.lstsq(X,y,rcond=None)[0]
 print(endpoint,'raw, adjusted',y.mean(),b[0])
 if table is old: assert round(b[0],3)==.147
def fit(w,response=y):
 r=np.sqrt(w)
 b,_,rank,_=np.linalg.lstsq(X*r[:,None],response*r,rcond=None)
 return b[0] if rank==4 else None
w=np.ones(len(a))
for val in (0.,0.214):
 assert np.isclose(fit(w,np.full(len(a),val)),val)
 assert np.isclose(fit(w,X@np.array([val,1.,2.,3.])),val)
print('raw adjusted',y.mean(),fit(w))
rng=np.random.default_rng(136)
def make_draw(series):
 levels,codes=np.unique(series,return_inverse=True)
 vals=[fit(codes!=i) for i in range(len(levels))]
 print(series.name,min(vals),max(vals))
 n=len(levels)
 return lambda:np.bincount(rng.integers(n,size=n),minlength=n)[codes]
site,order=map(make_draw,(a.site,a.order))
draws=[]
invalid=0
while len(draws)<2000:
 b=fit(site()*order())
 if b is None:
  invalid+=1
  assert invalid<=105
 else:draws.append(b)
print('invalid',invalid,'interval',np.quantile(draws,[.025,.975]))
