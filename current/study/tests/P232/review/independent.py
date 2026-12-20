from pathlib import Path
import csv,sys,scipy
from collections import defaultdict
from scipy.sparse import load_npz
print(sys.version,scipy.__version__)
def paired(d,r):
 return d&r
assert paired({1,2},{2,3})=={2} and not paired({1},{2}) and not paired(set(),set())
p=Path('../../../../analysis/sorting_draft/inputs')
def read(f):return csv.DictReader(open(p/f),delimiter='\t')
genes=defaultdict(set)
for line in open('../../P046/ids'):
 m,g=line.split()
 genes[m].add(g)
assert sum(map(len,genes.values()))==996
vi={r['gene'] for r in read(Path('../../P131/results.tsv').resolve()) if r['aa'] in ('I','V') and int(r['length'])>0}
allvi={m for m in genes if genes[m]<=vi}
def count(ids):return [sum((len(genes[m])>1)==x for m in ids) for x in (False,True)]
print('all VI',count(allvi))
assert count(allvi)==[388,105]
tax={r['genome']:tuple(r['canonical_gtdb_r232_classification'].split(';')[3:5]) for r in read('taxonomy_r232.tsv')}
trait={r['mag']:r for r in read('genome_traits.tsv')}
named={m for m in allvi if all(t[3:] not in ('','NA') for t in tax[m])}
good={m for m in named-set((p/'excluded_genomes.txt').read_text().split()) if all(float(trait[m][k])>=0 for k in ('gc_pct','n50','size_bp','completeness','contamination'))}
hq={m for m in good if float(trait[m]['completeness'])>=90 and float(trait[m]['contamination'])<=5}
def matches(ids):
 for key in sorted({tax[m] for m in ids}):
  group={m for m in ids if tax[m]==key}
  if min(count(group)):yield key,group
def describe(ids):
 cells=dict(matches(ids))
 print('eligible',count(ids),'paired',count(set().union(*cells.values())),'families',len(cells),'orders',len({o for o,f in cells}))
describe(named)
describe(good)
mat=(load_npz(p/'sample_by_mag_coverm_relative_abundance.npz')>0).tocsr()
col={int(r['mag_index']):r['mag_id'] for r in read('mag_index.tsv')}
samples={r['sample_id']:int(r['sample_index']) for r in read('design.tsv') if r['sample_index'] not in ('','NA')}
units=list(read(Path('../../P133/units.tsv').resolve()))
assert len(units)==30
def detect(u,k):
 return {col[i] for s in u[k].split(',') for i in mat[samples[s]].indices}&good
sites=defaultdict(set)
for u in units:
 for k in 'DSR':
  for m in detect(u,k):sites[m].add(u['site'])
common={m for m in good if len(sites[m])>=10}
describe(common)
for ids in [common, common&hq]:
 groups=[(u['site'],o,f,g) for u in units for (o,f),g in matches(ids&paired(detect(u,'D'),detect(u,'R')))]
 print('cells sites orders families species(single,multi)',len(groups),*[len({a[i] for a in groups}) for i in range(3)],count(set().union(*(a[3] for a in groups))))
