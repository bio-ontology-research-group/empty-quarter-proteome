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
import Bio
from Bio import SeqIO
print(Bio.__version__)
h={l.split()[0] for l in open('../P243/train.dom') if not l.startswith('#') and int(l.split()[16])-int(l.split()[15])>=63}
z=pd.read_table('../P243/panel.tsv').query('copies==1').set_index('genome')
z['x']=z.near.isin(h).astype(int)
assert z.index.is_unique and len(z)==130 and z.x.sum()==57
tax=read('taxonomy_r232','genome').iloc[:,-1].str.split(';',expand=True)
assert ('o__'+z.order==tax.loc[z.index,3]).all()
z[['order','family']]=tax.loc[z.index,[3,4]]
t=z.dropna().query("family not in ['f__','f__NA'] and order not in ['o__','o__NA']")
assert t.groupby('family').order.nunique().max()==1
def report(n,t):
 print(n,'negative positive families orders',*[t[t.x==i].index.nunique() for i in [0,1]],t.family.nunique(),t.order.nunique())
 if 'site' in t:print('sites cells',t.site.nunique(),t.groupby(['family','unit']).ngroups)
report('named',t)
report('paired before detection',paired(t,'family'))
f=t.groupby(['order','family','x']).size().unstack(fill_value=0)
print('max disjoint',f.min(axis=1).sum())
print(f[f.min(axis=1)>0])
f.to_csv('families.tsv',sep='\t')
al={r.id:str(r.seq).upper() for r in SeqIO.parse('../P046/all.aln','fasta')}
pairs=[]
for i,u in t.query('x==1').iterrows():
 for j,v in t[(t.x==0)&(t.family==u.family)].iterrows():
  a,b=al[u.gene],al[v.gene]
  p0=[x==y for x,y in zip(a,b,strict=True) if '-' not in (x,y)]
  pairs.append((i,j,u.family,u.order,len(p0)/max(len(s.replace('-','')) for s in (a,b)),sum(p0)/len(p0)))
q=pd.DataFrame(pairs,columns='pos neg family order coverage identity'.split())
q.to_csv('sequence.tsv',sep='\t',index=False)
q=q.query('coverage>=.7 and identity>=.7')
print('close pairs families orders',len(q),q.family.nunique(),q.order.nunique())
t=t.join(read('genome_traits','mag')[['completeness','contamination','size_bp','gc_pct','n50']]).dropna()
t=t[~t.index.isin((p/'excluded_genomes.txt').read_text().split())]
a=load_npz(p/'sample_by_mag_coverm_relative_abundance.npz').tocsc()[:,read('mag_index','mag_id').loc[t.index].mag_index.values].toarray()
assert np.isfinite(a).all() and (a>=0).all()
s=read('design','sample_id').sample_index
rows=[]
for u in pd.read_table('../P133/units.tsv').itertuples():
 D,S,R=[(a[s.loc[h.split(',')].astype(int).values]>0).any(0) for h in [u.D,u.S,u.R]]
 rows.append(t.assign(unit=u.Index,site=u.site,visit=u.visit,batch=u.batch,dual=D&R)[D|S|R])
w=pd.concat(rows)
v=w[w.groupby(level=0).site.transform('nunique')>=10]
report('eligible',v)
report('paired eligible',paired(v,'family').drop(columns=['site']))
k=['family','unit']
b=paired(v[v.dual],k)
report('paired',b)
report('quality',paired(b.query('completeness>=90 and contamination<=5'),k))
b.to_csv('pairs.tsv',sep='\t')
print('visits',b.visit.unique())
for label,g in [('all',b),('quality',b.query('completeness>=90 and contamination<=5'))]:
 close=[]
 for unit,s in g.groupby('unit'):
  sub=q[q.pos.isin(s.index)&q.neg.isin(s.index)]
  close.append(s.loc[s.index.isin(set(sub.pos)|set(sub.neg))])
 c=pd.concat(close) if close else g
 report('close '+label,c)
 print(c.visit.unique())
