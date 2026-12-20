import gzip, numpy as np,pandas as pd
from pathlib import Path
src=Path('../../../analysis/sorting_draft')
B=open('ids').readline().strip()
with gzip.open(src/'inputs/og_by_species.tsv.gz','rt') as h:
 old=set(next(l for l in h if l.startswith(B+'\t')).strip().split('\t')[2].split(','))
assert old=={g for g,q,f,a in map(str.split,open('roster')) if f==B}
print('old species',len(old))
from types import SimpleNamespace
a=SimpleNamespace(d=src/'inputs',stratum='family')
s=(src/'habitat_markers.py').read_text()
exec(s[s.index('T = pd.read_csv'):s.index('rows, cols, ogs')])
T=T.join(P[['km_all','km_all_nsite']])
T=T[(T.km_all_nsite>=10)&np.isfinite(T.km_all)&T.completeness.notna()&~T.index.isin(open(a.d/'excluded_genomes.txt').read().split())]
T['order']=T.order.fillna('missing')
F=pd.read_table('../P105/model.tsv',index_col=0)
pd.testing.assert_frame_equal(T[F.columns.drop(['x','keep'])],F.drop(columns=['x','keep']),check_dtype=False)
print('cohort matched',len(T))
