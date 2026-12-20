from pathlib import Path
import csv,sys,scipy, Bio
from scipy.sparse import load_npz
from Bio import SeqIO
from itertools import product
from collections import Counter
p=Path('../../../../analysis/sorting_draft/inputs')
def read(path):return csv.DictReader(open(path),delimiter='\t')
def index(table,key):return {r[key]:r for r in read(p/(table+'.tsv'))}
print(sys.version,scipy.__version__,Bio.__version__)
s={r['genome']:r for r in read('../../P243/panel.tsv') if r['copies']=='1'}
hit={x[0] for l in open('../../P243/train.dom') if not l.startswith('#') for x in [l.split()] if int(x[16])-int(x[15])+1>=64}
h={m for m in s if s[m]['near'] in hit}
assert len(s)==130 and len(h)==57
tax=index('taxonomy_r232','genome')
o,f={},{}
for m in s:o[m],f[m]=tax[m]['canonical_gtdb_r232_classification'].split(';')[3:5]
named={m for m in s if o[m] not in ('o__','o__NA') and f[m] not in ('f__','f__NA')}
al={r.id:str(r.seq).upper() for r in SeqIO.parse('../../P046/all.aln','fasta')}
def close(a,b):
 x,y=[al[s[m]['gene']] for m in (a,b)]
 n=sum('-' not in pair for pair in zip(x,y))
 k=sum(u==v!='-' for u,v in zip(x,y))
 return 10*n>=7*max(len(z.replace('-','')) for z in (x,y)) and 10*k>=7*n
def pair(g):
 return {(a,b) for a,b in product(g&h,g-h) if f[a]==f[b]}
def report(tag,g):
 pairs=pair(g)
 print(tag,'all,positive,families,orders',len(g),len(g&h),len(set(map(f.get,g))),len(set(map(o.get,g))))
 counts=Counter((f[m],m in h) for m in g)
 print('disjoint',sum(min(counts[z,0],counts[z,1]) for z in set(f.values())))
 for c in (False,True):
  v={(a,b) for a,b in pairs if not c or close(a,b)}
  print('close' if c else 'any','pairs,pos,neg,families,orders',len(v),len({a for a,b in v}),len({b for a,b in v}),len({f[a] for a,b in v}),len({o[a] for a,b in v}))
report('named',named)
t=index('genome_traits','mag')
avail={m for m in named-set((p/'excluded_genomes.txt').read_text().split()) if all(t[m][key] not in ('NA','','nan') for key in 'completeness contamination size_bp n50 gc_pct'.split())}
report('available',avail)
d=index('design','sample_id')
i=index('mag_index','mag_id')
a=load_npz(p/'sample_by_mag_coverm_relative_abundance.npz').tocsr()
units=list(read('../../P133/units.tsv'))
def detectable(u,m,c):return any(a[int(d[r]['sample_index']),int(i[m]['mag_index'])]>0 for r in u[c].split(','))
eligible={m for m in avail if len({u['site'] for u in units if any(detectable(u,m,c) for c in 'DSR')})>=10}
report('eligible',eligible)
for qual in (False,True):
 g={m for m in eligible if not qual or (float(t[m]['completeness'])>=90 and float(t[m]['contamination'])<=5)}
 for c in (False,True):
  rows=[(j,x,y) for j,u in enumerate(units) for x,y in pair({m for m in g if all(detectable(u,m,z) for z in 'DR')}) if not c or close(x,y)]
  print('quality,close',qual,c,'cells,orders,families,pos,neg,sites,visits',len({(j,f[x]) for j,x,y in rows}),len({o[x] for j,x,y in rows}),len({f[x] for j,x,y in rows}),len({x for j,x,y in rows}),len({y for j,x,y in rows}),len({units[j]['site'] for j,x,y in rows}),sorted({units[j]['visit'] for j,x,y in rows}))
