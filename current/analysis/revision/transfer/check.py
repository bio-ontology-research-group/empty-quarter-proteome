"""Recompute held-out scores directly by phylum and check all sign enumerations."""
from pathlib import Path
import numpy as np,pandas as pd,itertools,gzip,sys
from scipy import sparse
o=Path(__file__).parent
read=lambda f,**k:pd.read_table(f,**k)
su=read(o/'summary.tsv');s=read(o/'sites.tsv');links=read(o/'edges.tsv')
keys=['contrast','group','rule']
assert len(su)==18 and len(s)==600
for row in su.itertuples():
 def filt(df):return df[(df.contrast==row.contrast)&(df.group==row.group)&(df.rule==row.rule)]
 t=filt(s).set_index('site')
 a=filt(links).pivot(index='test',columns='train',values='weight').fillna(0).loc[t.index,t.index]
 assert (a.values[t.block.values[:,None]==t.block.values]==0).all()
 np.testing.assert_allclose(a.sum(axis=1),t.score,atol=1.e-14)
 assert row.correct==sum(t.score>0) and row.sites==len(t) and t.score.ne(0).all()
 wins=[]
 for switches in itertools.product((-1,1),repeat=6):
  z=np.take(switches,t.block)
  wins.append(sum(z*(a.values@z)>0))
 assert row.p==np.mean(np.array(wins)>=row.correct)
q=su[su.rule=='cross']
for i in q.index:
 assert q.at[i,"holm"]==min(1,max(len(J)*min(q.loc[list(J),"p"]) for n in range(1,7) for J in itertools.combinations(q.index,n) if i in J))
if '--full' in sys.argv:
 i=o.parents[1]/'sorting_draft/inputs'
 mag=read(i/'mag_index.tsv').set_index('mag_index').mag_id.sort_index()
 mag=mag[mag!=(i/'excluded_genomes.txt').read_text().strip()]
 tax=read(i/'taxonomy_r232.tsv').set_index('genome').loc[mag].canonical_gtdb_r232_classification
 ph=tax.str.split(';').str[1].values
 fm=tax.str.split(';').str[:5].str.join(';').values
 d=read(i/'design.tsv').query('included')
 b=read(i/'library_batches.tsv').query("assay=='shotgun' and not is_control").drop_duplicates('library_id',keep=False)
 y=d[['sample_id','sample_index','site','trip','compartment']].merge(b[['library_id','instrument_id','run_number','flowcell','extraction_kit','library_kit']],left_on='sample_id',right_on='library_id')
 a=sparse.load_npz(i/'sample_by_mag_coverm_relative_abundance.npz').toarray()[:,mag.index].astype(float)
 a/=np.maximum(a.sum(1,keepdims=True),1.e-15)
 obs=[]
 for (site,trip,*rest),g in y.groupby(['site','trip','extraction_kit','library_kit','instrument_id','run_number','flowcell']):
  vals={k:a[t.sample_index].mean(0) for k,t in g.groupby('compartment')}
  for k,u,w in [('RS','RootAdjacent','Surface'),('RD','RootAdjacent','Deep'),('DS','Deep','Surface')]:
   if u in vals and w in vals:obs.append([k,site,trip,vals[u]-vals[w]])
 e=pd.DataFrame(obs,columns=['contrast','site','trip','vector'])
 D=pd.DataFrame(np.stack(e.vector),index=pd.MultiIndex.from_frame(e.iloc[:,:3])).groupby(level=[0,1,2]).mean().groupby(level=[0,1]).mean()
 D=D-D.T.groupby(fm).transform('mean').T
 ann=read(o.parent/'annotations/reconciled_families.tsv.gz',usecols=['og','release_unassigned','release_informative']).set_index('og')
 cls=read(o.parent/'habitat_tests_by_family.tsv.gz',usecols=['family','cls']).set_index('family').cls
 mapping={k:j for j,k in enumerate(mag)}
 pool={'unassigned':[],'assigned':[]}
 with gzip.open(i/'og_by_species.tsv.gz','rt') as f:
  for line in f:
   name,_,mags=line.strip().split('\t')
   if name not in cls.index or name not in ann.index:continue
   ix=[mapping[x] for x in mags.split(',') if x in mapping]
   if len(ix)<20 or len(set(ph[ix]))<2:continue
   if cls.at[name]=='match, no function' and ann.at[name,'release_unassigned']:pool['unassigned'].append(ix)
   if cls.at[name]=='known function' and ann.at[name,'release_informative']>0:pool['assigned'].append(ix)
 for group,sets in pool.items():
  assert len(sets)==su[su.group==group].families.iloc[0]
  incidence=sparse.csr_matrix((np.ones(sum(map(len,sets))),np.concatenate(sets),np.r_[0,np.cumsum(list(map(len,sets)))]),shape=(len(sets),len(mag)))
  for k,H in D.groupby(level=0):
   t=s[(s.contrast==k)&(s.group==group)&(s.rule=='cross')].set_index('site').loc[H.index.get_level_values(1)]
   for block in range(6):
    test=t.block.values==block
    train=H.values[~test].mean(0)
    total=incidence@train
    pred=H.values[test]
    values={r:np.zeros(len(pred)) for r in ['cross','pooled','omit_largest']}
    top=ph=='p__Actinomycetota'
    other=incidence@(train*~top)
    for p in set(ph):
     use=ph==p;vo=incidence[:,use]@pred[:,use].T
     within=incidence[:,use]@train[use]
     values['pooled']+=total@vo
     values['cross']+=(total-within)@vo
     if p!='p__Actinomycetota':values['omit_largest']+=(other-within)@vo
    for rule,v in values.items():
     truth=s[(s.contrast==k)&(s.group==group)&(s.rule==rule)].set_index('site').loc[t.index[test]].score
     np.testing.assert_allclose(v,truth,atol=1.e-12)
print('All 600 held-out predictions, block tests and Holm family checked',sys.argv[1:])
