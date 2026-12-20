import sys, numpy as np,pandas as pd, scipy
from pathlib import Path
p=Path('../analysis/revision')
sys.path.insert(0,str(p/'batch'))
import refit as r
print(sys.version,np.__version__,pd.__version__,scipy.__version__)
def mixed(C,U,G):
 return {G[i] for i in U&C}&{G[i] for i in U-C}
assert mixed({0,1},{0,1,2},'aab')==set()
assert mixed({0},{0,1,2},'aab')=={'a'}
T=r.read(r.INPUTS/'genome_traits.tsv').set_index('mag')
R=r.read(r.INPUTS/'taxonomy_r232.tsv').set_index('genome').iloc[:,-1].str.split(';',expand=True)
ranks=['domain','phylum','class','order','family','genus']
for i,k in enumerate(ranks):T[k]=R[i].str[3:].replace('',np.nan)
from types import SimpleNamespace
a=SimpleNamespace(stratum='family')
src=(r.UPSTREAM/'habitat_markers.py').read_text()
exec(src[src.index('def stratum'):src.index("T['stratum']")])
G=T.apply(stratum,axis=1).to_dict()
D,X,names,excluded=r.load()
U=set(T.index)-excluded
assert len(U)==5437
M=r.read(p/'biology/results/figure3d_source_rows.tsv').query("analysis=='original' and cog=='N' and direction=='+' and variable in ['RS','RD']")
C={v.family:set(v.catalogue_carrier_genomes.split(','))&U for v in r.read(p/'biology/evidence/family_carriers.tsv.gz').itertuples() if v.family in set(M.family)}
B,= [c for c in C.values() if len(c)==38]
assert len(C)==18 and len(M)==19
H={}
for pair in r.PAIRS[:2]:
 for exact in [False,True]:
  _,vals=r.comparison_sites(D[D.batch_status=='complete'] if exact else D,X,pair,exact)
  h=set(names[np.isfinite(vals).sum(0)>=10])&U&set(T.index[T.completeness>=0])
  assert len(h)==dict(RS=[2494,1894],RD=[2858,2316])[pair[0]][exact]
  H[pair[0],exact]=h
rows=[]
for v in M.itertuples():
 if v.ko=='ko:K02392':continue
 c=C[v.family]
 row=[v.family,v.ko,v.variable,len(c),len(c-B)]
 for exact in [False,True]:
  h=H[v.variable,exact]
  assert len(mixed(c,h,G))>=3 and len(c)>=20
  row.extend([len(c&(h-B)),len(mixed(c,h-B,G))])
 rows.append(row)
out=pd.DataFrame(rows,columns='family ko contrast soil remaining full_carriers full_groups matched_carriers matched_groups'.split())
print(out.iloc[:,1:].to_string(index=False))
out.to_csv('tests/P072/counts.tsv',sep='\t',index=False)
