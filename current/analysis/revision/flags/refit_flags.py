from pathlib import Path
import pandas as pd,numpy as np,subprocess,sys
d=Path(__file__).resolve().parent
s=d.parents[1]/'sorting_draft'
src=s/'inputs'
base=pd.read_table(src/'genome_traits.tsv',low_memory=False).set_index('mag')
p=pd.read_table(src/'q4_species_pref.tsv').set_index('mag')
f=pd.read_table(d/'rep_contamination_flags.tsv').set_index('rep')
b=pd.read_table(d/'rep_frequency_by_batch.tsv').set_index('rep')
u=set((d/'mag_exclusion_union.txt').read_text().split())
assert u==set((d/'excl_v2_noflagged.txt').read_text().split())|set(pd.read_table(d/'trip4_genus_mag_matches.tsv').rep)
for name in ['remove','score']:
 out=d/name;out.mkdir(exist_ok=True)
 bad=set((src/'excluded_genomes.txt').read_text().split())
 g=base.copy()
 cov=['completeness','contamination','size']
 if name=='remove':bad|=u
 else:
  g['frequency']=f.score.reindex(g.index)
  g['missing']=g.frequency.isna().astype(int)
  g.frequency=g.frequency.fillna(g.frequency.median())
  cov+=['frequency','missing']
 g.to_csv(out/'genome_traits.tsv',sep='\t')
 p.loc[~p.index.isin(bad)].to_csv(out/'q4_species_pref.tsv',sep='\t')
 for file in ['og_by_species.tsv.gz','taxonomy_r232.tsv']:
  if not (out/file).exists():(out/file).symlink_to('../../../sorting_draft/inputs/'+file)
 subprocess.run([sys.executable,s/'habitat_markers.py',out,out/'screen','--perm','0','--splits','0','--cov',','.join(cov),'--cov-both'],check=True)
 text=(s/'tree_markers.py').read_text().replace("['completeness', 'contamination', 'size']",repr(cov)).replace('df = k - 3 - 1','df = k - Cc.shape[1] - 1').replace('    for a in range(0, len(idx), 4000):','    Ms = [sp.csr_matrix(M) for M in Ms]\n    for a in range(0, len(idx), 4000):')
 subprocess.run([sys.executable,'-c',text,out,src/'bac120.tree',src/'ar53.tree',out/'screen.tsv.gz',out/'tree'],check=True)
