import pandas as pd,numpy as np,sys,gzip,Bio
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from functools import cache
print(sys.version,pd.__version__,np.__version__,Bio.__version__)
a=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
aa='ACDEFGHIKLMNPQRSTVWY'
@cache
def freq(s):return np.array([s.count(x) for x in aa])/len(s)
@cache
def selfscore(s):return a.score(s,s)
def sim(s,t):return a.score(s,t)/np.sqrt(selfscore(s)*selfscore(t))
def credit(scores,f):
 return f[scores==scores.max()].mean()
assert sim(aa,aa)==1 and sim(aa,aa[::-1])<.9
assert credit(np.array([-np.linalg.norm(freq(x)-freq(aa)) for x in [aa,aa[::-1]]]),np.array([1,0]))==.5
D=pd.read_table('../P053/targets').set_index('gene_n')
S={}
for r in SeqIO.parse(gzip.open('../P053/members.gz','rt'),'fasta'):
 if r.id in D.index:
  assert r.id not in S
  s=str(r.seq).removesuffix('*')
  if 'partial=00' in r.description and set(s)<=set(aa):S[r.id]=s
D['s']=D.index.map(S)
print('too short',D[D.s.str.len()<300].groupby('f').size())
D=D[~D.g.isin(D[D.s.isna()|(D.s.str.len()<300)].g)].copy()
n=D.groupby('order').g.nunique()
print(n,len(D))
assert n.sum()>=25 and (n>=2).sum()>=4
B=pd.read_table('../P052/copies.tsv').query('hit==1').set_index('gene_n')
D['family']=B.family_n
common=D[D.f].family.mode()[0]
assert common=='38PRr2__single_SemiBin_71::38PRr2_1103816_11'
rows=[]
for g,d in D.groupby('g'):
 o=d.order.iloc[0]
 ref=D[D.f & (D.order!=o)]
 for end,sl in [('N',slice(150)),('C',slice(-150,None))]:
  X=np.array([[(sim(s[sl],t[sl]),-np.linalg.norm(freq(s[sl])-freq(t[sl]))) for t in ref.s] for s in d.s])
  mask=X[:,:,0]>=.9
  X[mask]=-np.inf
  top=X.max(axis=1)
  assert np.isfinite(top).all()
  for subset,m in [('all',np.ones(len(d),bool)),('common',(d.family==common).values)]:
   if not d.f.values[m].any() or m.sum()<2:continue
   rows.append([g,o,end,subset,m.sum(),mask[m].sum(),1/m.sum(),*[credit(x,d.f.values[m]) for x in top[m].T]])
  if 'pilot' in sys.argv:print(d.f.values,top)
 if 'pilot' in sys.argv:print(rows);quit()
z=pd.DataFrame(rows,columns='g order end subset k excluded chance align comp'.split())
z.to_csv('results.csv',index=False)
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col='genome')
z['genus']=z.g.map(t.canonical_gtdb_r232_classification.str.split(';').str[5])
assert z.genus.notna().all()
cols=['chance','align','comp']
for label,q in z.groupby('subset'):
 for end,e in q.groupby('end'):
  m=e.groupby('order')[cols].mean()
  print(label,end,len(e),e.excluded.sum(),e['align'].sum(),e.comp.sum(),m.to_string(),m.mean().to_dict())
  print('omit',((m.sum()-m)/(len(m)-1)).agg(['min','max']))
  print('genus',e.groupby(['order','genus'])[cols].mean().groupby(level=0).mean().mean().to_dict())
  h=e[e.g.isin(t[(t.checkm_completeness>=90)&(t.contamination<=5)].index)]
  print('hq',len(h),h.groupby('order')[cols].mean().mean().to_dict())
