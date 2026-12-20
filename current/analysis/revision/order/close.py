from pathlib import Path
import pandas as pd,numpy as np
d=Path(__file__).resolve().parent
s=d.parents[1]/'sorting_draft'
x=pd.read_table(s/'inputs/design.tsv').query('included == True')
y=x.groupby('compartment').extract_dna
assert y.count().tolist()==[95,138,67] and y.median().round(2).tolist()==[.12,.81,.05]
assert x.extract_dna.gt(0).sum()==267
a=x[x.dna_concentration.notna()]
assert len(a)==253 and a.matched_amplicon.all() and np.allclose(a.dna_concentration,a.extract_dna)
q=pd.read_table(d/'results/tuning_extra.tsv').query('mode=="full"')
assert len(q)==3
with open(d/'tuned.tex','w') as f:
 for n,r in zip(['Carbon use','Ionic stress','Motility'],q.itertuples()):
  f.write(f'{n} & {r.organisms} & {r.n} & {r.prev:.5f} & {r.base:.5f} & {r.habitat:.5f} & {r.gain:.6f} ({r.low:.6f} to {r.high:.6f})'+r' \\'+'\n')
