from pathlib import Path
import pandas as pd,numpy as np,gzip,sys,zipfile
out=Path('source-data')
base=Path('../analysis')
r=base/'revision'
sys.path.insert(0,str(r/'batch'))
import refit as b
d,a,n,e=b.load()
a[:,np.isin(n,list(e))]=0
prop=a/a.sum(1,keepdims=True)
p=pd.read_table(r/'rank/ranked.tsv').query('priority')
print(p.drop_duplicates('family')[['class','release_unassigned']].value_counts())
print('retention',p.query('variable!="km"')[['binary_detection','both_detected']].sum())
call=pd.read_table(r/'genera/results/call_evidence.tsv.gz')
for name in ['release_unassigned','sequence_dark']:
 for z in ['permissive','strict']:
  u=call[call[name]&call[z]]
  print(name,z,len(u),(u.assigned_genera>=5).sum(),u.all_carriers_assigned.sum())
sup=pd.read_table(r/'resampling/site_support.tsv').query('distinct>=.9')
print('distinct',len(sup),sup.family.nunique())
print('omit',pd.read_table(r/'rank/omit.tsv').query('omitted=="(4, 5)"').query("family in @p.family").passes.sum())
loc=pd.read_table('tests/P123/local.tsv').query('eligible')
print(loc.phylum.value_counts())
p=p.query('variable!="km"')
bad=set((r/'flags/mag_exclusion_union.txt').read_text().split())
m={}
ids=tuple(p.family)
for l in gzip.open(b.INPUTS/'og_by_species.tsv.gz','rt'):
 if l.startswith(ids):
  f,_,s=l.strip().split('\t')
  if f in ids: m[f]=set(s.split(','))-e
D,C=[m[f] for f in [p.query('cooc_group==@g').family.iloc[0] for g in ['M90','M11']]]
L=set(pd.read_table('tests/P276/linked.tsv').genome)
assert L<=D&C
groups=dict(L=L,other=(D&C)-L,Donly=D-C,Conly=C-D)
tax=pd.read_table(b.INPUTS/'taxonomy_r232.tsv').set_index('genome').iloc[:,-1]
pref=pd.read_table(b.INPUTS/'q4_species_pref.tsv').set_index('mag')
v=pd.read_table(b.INPUTS/'genome_traits.tsv').set_index('mag')[['size_bp','completeness','contamination']]
v['stratum']=tax.map(lambda x:next(g for g in x.split(';')[4::-1] if g[3:] not in ('','NA')))
v=v.join(pref[['RD_all','RD_all_n']]).drop(index=list(e))
for k,s in groups.items(): v[k]=v.index.isin(s).astype(int)
v['flag']=v.index.isin(bad)
v.to_csv(out/'species.tsv.gz',sep='\t')
mags=sorted(set.union(*m.values()))
pd.DataFrame({p[p.family==k].cooc_group.iloc[0]:[int(i in m[k]) for i in mags] for k in m},index=mags).to_csv(out/'membership.tsv.gz',sep='\t')
t=d[['sample_id','site','trip','compartment','batch_status','batch','extract_dna']].copy()
t['denominator']=a.sum(1)
pd.concat([t,pd.DataFrame(a[:,pd.Index(n).get_indexer(mags)],columns=mags)],axis=1).to_csv(out/'carrier-input.tsv.gz',sep='\t')
p[['family','cooc_group','variable','direction','screen_t','pfam','distinct']].to_csv(out/'priority.tsv',sep='\t',index=False)
z=zipfile.ZipFile(base.parent/'data/SupplementaryData5.zip')
read=lambda k,**kw:pd.read_table(z.open(k+'.tsv'),**kw)
idx=read('matches',header=None).values
y=read('rna_counts',index_col=0)
gen=read('genes',index_col=0)
rows=np.unique(idx.ravel())
assert y.index.is_unique and gen.index.is_unique
y.loc[rows].assign(genome=gen.loc[rows].ct.str.split(':').str[0]).to_csv(out/'rna-subset.tsv.gz',sep='\t')
for k in ['matches','library']:(out/(k+'.tsv')).write_bytes(z.read(k+'.tsv'))
print(read('stress').query('label=="hydrophilic"').to_string(index=False)[:375])
print(read('rna').query('subset=="long" and rep=="CEF"')[['phase','OR','low','high']])
