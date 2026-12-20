from pathlib import Path
import csv,numpy as np,scipy.sparse as sp
from collections import defaultdict
R=Path('../../../analysis')
I=R/'sorting_draft/inputs'
def rows(p):return csv.DictReader(open(p),delimiter='\t')
gen={r['mag_id']:int(r['mag_index']) for r in rows(I/'mag_index.tsv')}
exc=set((I/'excluded_genomes.txt').read_text().split())
tax={r['genome']:r for r in rows(I/'taxonomy_r232.tsv') if ';p__Actinomycetota;' in r['canonical_gtdb_r232_classification'] and r['genome'] not in exc}
F={r['genome'] for r in rows('../P050/audit.tsv')}
U=set(); fam=set(); other=set()
for r in csv.reader(open('calls'),delimiter='\t'):
 if r[0] in tax:
  assert r[11]=='COG3795'
  U.add(r[0]);fam.add(r[7])
  if r[7].split('::')[1]!='30PRr3_1046076_3':other.add(r[0])
assert F<=U
print(len(U),len(F),len(U-F),len(F&other),len(fam))
quality={g for g in U if float(tax[g]['checkm_completeness'])>=90 and float(tax[g]['contamination'])<=5}
print('quality',len(quality),len(quality&F))
lib={r['sample_id']:int(r['sample_index']) for r in rows(I/'design.tsv') if r['included']=='True'}
M=sp.load_npz(I/'sample_by_mag_coverm_relative_abundance.npz').astype(float)
groups=[F,U-F,U,quality,U-{g for g in U if ';o__Actinomycetales;' in tax[g]['canonical_gtdb_r232_classification']},set(gen)-exc]
val=np.stack([np.asarray(M[:,[gen[g] for g in group]].sum(axis=1)).ravel() for group in groups],1)
def mean(ids):
 v=val[[lib[i] for i in ids.split(',')]]
 return (100*v[:,:-1]/v[:,[-1]]).mean(0)
v=defaultdict(list)
for r in rows(R/'revision/batch/results/matched_units.tsv'):
 if r['contrast']=='RS' and r['exact']=='True':
  v[int(r['site']),r['visit']].append(mean(r['left_libraries'])-mean(r['right_libraries']))
print('visits',len(v))
for drop in [None,'trip5']:
 a=defaultdict(list)
 for (s,t),x in v.items():
  if t!=drop:a[s].append(np.mean(x,0))
 z=np.stack([np.mean(a[s],0) for s in sorted(a)])
 print(drop,len(z),z.mean(0))
 if not drop:
  np.testing.assert_allclose(z[:,:3],np.loadtxt('sites.tsv',skiprows=1)[:,1:],atol=1e-10)
  print(np.percentile(z[np.random.default_rng(51).integers(30,size=(10000,30))].mean(1),[2.5,97.5],axis=0))
  print((z>0).sum(0),np.median(z,0))
