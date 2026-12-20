"""Generate manuscript entries after checking cohort, sign and cross-table invariants."""
from pathlib import Path
import numpy as np,pandas as pd
def generate(get,number,table):
 a=get('profiles/results/joint_associations')
 h=get('profiles/results/family_evidence').set_index('family')
 e=pd.read_table('revision/profiles/results/joint_member_evidence.tsv.gz',keep_default_na=False)
 v=get('profiles/results/joint_profile_hits')
 m=get('annotations/marker_annotation_evidence')
 assert len(a)==42 and a.family.nunique()==39 and not e.gene.duplicated().any()
 assert len(m[m.stable])==40 and (m.lit_class=='i').sum()==16
 number('litN',int(m.lit_class.eq('i').sum()))
 k=a.query("variable=='km' and consensus_unassigned")
 f=k[k.release_unassigned]
 assert len(k)==7 and len(f)==5 and k.batch_all_three_same_direction.all()
 assert set(f[f.member_named_genes==0].pfam)=={'DUF305','DUF1003'}
 number('jointUn',len(k));number('jointRelease',len(f))
 for dom,genes,count,code in [('DUF305',285,271,'PF03713'),('DUF1003',392,377,'PF06210')]:
  r=f[f.pfam==dom].iloc[0]
  q=e[e.family==r.family]
  assert q.genome.nunique()==r.species and q.phylum.nunique()==r.phyla
  assert len(q)==genes==h.loc[r.family,'members'] and (q.pfam==dom).sum()==count
  assert set(q.pfam)<={dom,'-',''} and not q.product_named.any()
  assert v[(v.family==r.family)&v.accession.str.startswith(code)&(v.domain_evalue<=.001)].shape[0]==1
  assert (r.direction=='+')==(dom=='DUF305')
  number(dom+'N',int(r.species));number(dom+'Phy',int(r.phyla))
  number(dom+'Genes',genes);number(dom+'Hits',count);number(dom+'Blocks',100*r.support_block10,'.0f')
 s=get('mask/summary')
 for r in s.itertuples():
  name=('loose' if r.rule=='permissive' else 'strict')+('Hidden' if r.masked else 'Open')
  if r.choice=='fixed':
   number(name+'Weight',100*r.weighted,'.0f')
  else:
   number(name+'Precision',100*r.precision,'.1f');number(name+'Coverage',100*r.coverage,'.2f')
 number('voteExposure',100*s.exposed.mean(),'.1f')
 d=get('transfer/summary')
 rows=[]
 for group,display in [('unassigned','Unassigned'),('assigned','Assigned')]:
  for contrast in ['RS','RD','DS']:
   z=d[(d.group==group)&(d.contrast==contrast)].set_index('rule')
   t=z.loc['cross']
   number(group+contrast,int(t.correct));number('test'+contrast,int(t.sites))
   number(group+'Multi',int(t.families))
   rows.append([display,'/'.join(contrast),int(t.sites),z.loc['pooled','correct'],t.correct,z.loc['omit_largest','correct'],f'{t.p:g}',f'{t.holm:g}'])
 number('transferQ',d.holm.min(),'.3f')
 table('transfer/rows',rows)
 a=get('weights/pair_baseline_sensitivity')
 b=get('shared/results/verified_runs').query("share==1 and rule=='matched_pairs'").set_index(['nplant','replicate']).sort_index()
 stats=a.dropna(subset=['nplant']).groupby(['method','nplant','replicate'])[['calls','true_signed']].sum()
 np.testing.assert_array_equal(stats.loc['published'],b[['calls','signed']])
 stats['precision']=stats.true_signed/stats.calls
 c=a[a.nplant.isna()].set_index(['method','contrast'])
 rows=[]
 for key,name in [('published','Equal'),('brownian','Inverse distance'),('brownian_plus_tip_noise','Inverse shifted distance')]:
  x=stats.loc[key]
  assert c.loc[key].shape[0]==4
  z=x.loc[100]
  rows.append([name,*[int(c.loc[(key,i),'calls']) for i in ['RS','RD','DS','km']],int(x.loc[0].calls.max()),int((x.loc[0].calls>0).sum()),f'{z.calls.median():g}',f'{z.true_signed.median():g}',f'{100*z.precision.median():.2f}'])
 table('weights/rows',rows)
 w=get('shared/results/recount').query("rule=='three' and share==1 and nplant>0")
 for r in w.itertuples():number('overlap'+str(r.nplant),100*r.overlap,'.1f')

 for i in ['RS','RD','DS','km']:number('pair'+i,int(c.loc[('published',i),'calls']))
 assert stats.loc['brownian'].groupby('nplant').precision.median().max()<.01
 r=get('resampling/site_support')
 assert r.site_support.equals(r.weighted) and len(r)==986
 number('distinctPair',int((r.distinct>=.9).sum()))
 number('intersectPair',int(((r.distinct>=.9)&(r.weighted>=.9)).sum()))
 z=get('resampling/transect_resampling_compare').set_index('family')
 for k in ['fixed','repeat','unique']:number(k+'Block',int(z[k].ge(.9).sum()))
 for dom in ['DUF305','DUF1003']:
  seq=f.loc[f.pfam==dom,'family'].item()
  assert z.loc[seq].min()>=.9 and r.loc[r.family==seq,'distinct'].min()>=.9
  number(dom+'Distinct',100*z.loc[seq,'unique'],'.0f')
