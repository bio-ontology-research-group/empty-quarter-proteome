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
pair={r['genome'] for r in rows('../P050/audit.tsv') if r['next']=='pair'}
orders={g:tax[g]['canonical_gtdb_r232_classification'].split(';')[3] for g in F}
lib={r['sample_id']:int(r['sample_index']) for r in rows(I/'design.tsv') if r['included']=='True'}
M=sp.load_npz(I/'sample_by_mag_coverm_relative_abundance.npz').astype(float)
groups=[F,pair]+[{g for g in F if orders[g]==o} for o in sorted(set(orders.values()))]+[set(gen)-exc]
freq=[len(group&pair)/len(group) for group in groups[2:-1]]
val=np.stack([np.asarray(M[:,[gen[g] for g in group]].sum(axis=1)).ravel() for group in groups],1)
def mean(ids):
 v=val[[lib[i] for i in ids.split(',')]]
 return (100*v[:,:-1]/v[:,[-1]]).mean(0)
v=defaultdict(list)
for r in rows(R/'revision/batch/results/matched_units.tsv'):
 if r['contrast']=='RS' and r['exact']=='True':
  v[int(r['site']),r['visit']].append(mean(r['left_libraries'])-mean(r['right_libraries']))
print('visits',len(v))
a=defaultdict(list)
for (s,t),x in v.items():a[s].append(np.mean(x,0))
for r in rows('sitesTrue.tsv'):
 x=np.mean(a[int(r['site'])],0)
 np.testing.assert_allclose([x[0],x[1],x[2:]@freq],[float(r[k]) for k in ('total','paired','expected')],atol=1e-10,rtol=0)
print(len(a),freq,'verified')
