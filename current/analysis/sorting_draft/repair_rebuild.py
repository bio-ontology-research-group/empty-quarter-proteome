import sys,json
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
# The input is an auditable per-genome table: source, site, phylum, length, ribosomal controls and repair counts.
I,O=sys.argv[1:];O=Path(O);O.mkdir(exist_ok=True,parents=True);m=pd.read_csv(I,sep='\t')
excluded='V42PRr2__single_SemiBin_33';cols=[c for c in m if c.startswith('KEGG repair')]
for label,keep in [('catalogue',pd.Series(True,index=m.index)),('soil',m.genome!=excluded),('soil_ribo10',(m.genome!=excluded)&(m.ribosomal>=10))]:
 x=m[keep].copy();lx=np.log10(x.length);lx=lx-lx.groupby(x.phylum).transform('mean')
 for c in cols:
  yc=x[c]-x.groupby('phylum')[c].transform('mean');x['adjusted|'+c]=yc-(lx*yc).sum()/(lx**2).sum()*lx
 ag={c:'mean' for c in cols+['adjusted|'+c for c in cols]};ag.update(genome='size',source='first',kind='first');s=x.groupby('site').agg(ag).rename(columns={'genome':'n_genomes'}).reset_index();s=s[s.n_genomes>=8];s.to_csv(O/(label+'_sites.tsv'),sep='\t',index=False)
 out=[]
 for c in cols:
  for tag,z in [('all',s),('exclude_global',s[s.source!='Global desert survey'])]:
   d=z[z.kind=='desert'];o=z[z.kind=='other soil'];eq=z[z.site.str.startswith('Rub')].iloc[0];a='adjusted|'+c
   out.append(dict(trait=c,comparison=tag,eq_genomes=int(eq.n_genomes),eq_raw=eq[c],other_raw=o[c].mean(),eq_adjusted_vs_other=eq[a]-o[a].mean(),desert_adjusted_vs_other=d[a].mean()-o[a].mean(),p=mannwhitneyu(d[a],o[a]).pvalue,desert_sites=len(d),other_sites=len(o)))
 pd.DataFrame(out).to_csv(O/(label+'_summary.tsv'),sep='\t',index=False)
print('REPAIR_REBUILD_COMPLETE',len(m),'genomes; excluded',sum(m.genome==excluded))
