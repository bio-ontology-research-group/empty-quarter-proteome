import pandas as pd,numpy as np,scipy,platform
from pathlib import Path
from scipy.sparse import load_npz
print(platform.python_version(),pd.__version__,np.__version__,scipy.__version__)
def paired(t,k):
 return t[t.groupby(k).x.transform('nunique')==2]
toy=pd.DataFrame(dict(f=list('aabb'),x=[0,1,1,1],d=[1]*4,r=[1,0,1,1]))
assert len(paired(toy,'f'))==2 and paired(toy.query('d*r>0'),'f').empty
print('pilot passed')
p=Path('../../../analysis/sorting_draft/inputs')
def read(n,k):return pd.read_table(p/(n+'.tsv'),index_col=k,low_memory=False)
d=pd.read_csv('../P046/ids',sep=' ',names=['mag','gene']).set_index('gene')
q=pd.read_table('../P131/results.tsv',index_col='gene')
z=d.join(q[['aa','length']]).groupby('mag').agg(x=('aa','size'),ok=('aa',lambda a:a.isin(['V','I']).all()),length=('length','mean')).query('ok').copy()
z.x=(z.x>1).astype(int)
assert len(z)==493 and z.x.sum()==105
t=read('genome_traits','mag').loc[z.index,['completeness','contamination','size_bp','gc_pct','n50']].join(z)
tax=read('taxonomy_r232','genome').iloc[:,-1].str.split(';',expand=True)
t[['order','family']]=tax.loc[t.index,[3,4]]
t=t.dropna()
t=t[~t.index.isin((p/'excluded_genomes.txt').read_text().split())&~t.family.isin(['f__','f__NA'])&~t.order.isin(['o__','o__NA'])]
def report(n,t):
 print(n,'single multi families orders',*[t[t.x==i].index.nunique() for i in [0,1]],t.family.nunique(),t.order.nunique())
 if 'site' in t:print('sites cells',t.site.nunique(),t.groupby(['family','unit']).ngroups)
report('named',t)
report('paired before detection',paired(t,'family'))
a=load_npz(p/'sample_by_mag_coverm_relative_abundance.npz').tocsc()[:,read('mag_index','mag_id').loc[t.index].mag_index.values].toarray()
assert np.isfinite(a).all() and (a>=0).all()
s=read('design','sample_id').sample_index
rows=[]
for u in pd.read_table('../P133/units.tsv').itertuples():
 D,S,R=[(a[s.loc[h.split(',')].astype(int).values]>0).any(0) for h in [u.D,u.S,u.R]]
 rows.append(t.assign(unit=u.Index,site=u.site,dual=D&R)[D|S|R])
w=pd.concat(rows)
v=w[w.groupby(level=0).site.transform('nunique')>=10]
report('eligible',v)
report('paired eligible',paired(v,'family').drop(columns=['site']))
k=['family','unit']
b=paired(v[v.dual],k)
report('paired',b)
report('quality',paired(b.query('completeness>=90 and contamination<=5'),k))
b.to_csv('pairs.tsv',sep='\t')
