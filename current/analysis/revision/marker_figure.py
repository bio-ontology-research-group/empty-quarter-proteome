from pathlib import Path
import pandas as pd
import tempfile,shutil,subprocess,sys
out=Path(__file__).resolve().parent
r=out.parent/'sorting_draft/results'
with tempfile.TemporaryDirectory(dir=out) as d:
 d=Path(d)
 for name in ['site_resample_intervals.tsv','lineage_replication.tsv']:(d/name).symlink_to(r/name)
 c=pd.read_table(r/'habitat_marker_candidates.tsv.gz')
 h=pd.read_table(out/'resampling/site_support.tsv')
 c=c.merge(h[['family','variable','distinct']],on=['family','variable'],how='left',validate='one_to_one')
 c['site_support']=c.distinct.fillna(c.site_support)
 c.to_csv(d/'habitat_marker_candidates.tsv.gz',sep='\t',index=False)
 m=pd.read_csv(out/'habitat_tests_by_family.tsv.gz',sep='\t',index_col=0)
 x=pd.read_csv(r/'marker_intersections.tsv',sep='\t')
 for z in pd.read_csv(out/'benchmarks/precision_changes_sparse.tsv',sep='\t').itertuples():
  col='q_'+z.contrast+('_tree' if z.test=='tree' else '')
  assert abs(m.at[z.family,col]-z.q_full)<1.e-12 and z.other_q>.05

  label={'DS':'subsurface vs surface','km':'transect position'}[z.contrast]
  x.loc[(x.model=='tree')&(x.variable==label),'main' if z.test=='screen' else 'alt']+=1
 shutil.copy(out/'biology/results/figure3d_counts.tsv',d)
 x.to_csv(d/'marker_intersections.tsv',sep='\t',index=False)
 m.to_csv(d/'habitat_tests_by_family.tsv.gz',sep='\t',compression={'method':'gzip','compresslevel':1})
 subprocess.run([sys.executable,r.parent/'make_marker_figure.py',d,out.parent/'figures/sorting'],check=True)
 shutil.copy(d/'marker_figure_counts.tsv',out)
