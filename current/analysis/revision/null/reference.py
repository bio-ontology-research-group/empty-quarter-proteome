"""Cross-check a resampled null with the archived regression implementations."""
from pathlib import Path
import tempfile,subprocess,sys,os
import numpy as np,pandas as pd
import stability as st
origin=st.raw/'s03'
with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as d:
 d=Path(d)
 for f in (origin/'in').iterdir():
  if f.name!='q4_species_pref.tsv':(d/f.name).symlink_to(f.resolve())
 st.make(1).to_csv(d/'q4_species_pref.tsv',sep='\t')
 sys.path.insert(0,str(st.root.parent/'benchmarks'))
 from precision import copy_precision_scripts
 copy_precision_scripts(d,True)
 os.environ['TREE_LAMBDAS']='1.0,0.95,0.9'
 subprocess.run([sys.executable,d/'habitat_markers.py',d,d/'main','--cov','completeness,contamination,size','--cov-both','--perm','0','--splits','0'],check=True)
 subprocess.run([sys.executable,d/'tree_markers.py',d,d/'bac120.tree',d/'ar53.tree',d/'main.tsv.gz',d/'tree'],check=True)
 a,b=[st.read(d/f'{x}.tsv.gz') for x in ('main','tree')]
 expected=pd.read_table(st.out/'d001.tsv').query('simulation==3')
 tested=pd.read_table(st.out/'s03.tsv').set_index(['key','family'])
 for x in expected.itertuples():
  k=x.key;f=x.family;v=tested.at[(k,f),'sign']
  hit=all(g.at[f,'q_'+k]<.05 and g.at[f,'t_'+k]*v>0 for g in (a,b))
  assert hit==x.returned
 print(len(expected),'candidate calls independently reproduced, simulation 3 site draw 1')
