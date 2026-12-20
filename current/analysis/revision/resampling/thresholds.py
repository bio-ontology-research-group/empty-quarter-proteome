from pathlib import Path
import numpy as np,pandas as pd,os,scipy.sparse as sp
study=Path(__file__).resolve().parents[2]/'sorting_draft'
IN=str(study/'inputs')
z=(study/'site_resample.py').read_text()
script=z[z.index('z = np.load'):z.index("os.makedirs(f'{W}/in")]
p=pd.read_table(study/'inputs/q4_species_pref.tsv').set_index('mag')
for DRAW in [0,301,302,303]:
 exec(script)
 for k,c1,c2 in [('RS','RootAdjacent','Surface'),('RD','RootAdjacent','Deep'),('DS','Deep','Surface')]:
  c=k+'_all'
  v=out.set_index('mag')[c].where(out.set_index('mag')[c+'_n']>=10)
  first=p[c].where(p[c+'_n']>=10).reindex(v.index)
  original=first.abs()>1
  if DRAW==0:
   a=[(t[c1][1],t[c2][1]) for s in units.values() for t in s.values() if c1 in t and c2 in t]
   l,r=np.stack(a,axis=1)[:,:,first.notna()]
   print(k,'one-sided', (l^r).sum()/(l|r).sum(),'stored',original.sum(),'max error',(v-first).abs().max(),'near',first.abs().eq(1).sum())
  print(DRAW,k,(v.abs()>1).sum(),(original&(v.abs()>1)&(v*first>0)).sum())
