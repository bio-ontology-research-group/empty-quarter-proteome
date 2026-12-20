import csv,gzip
from collections import defaultdict,Counter
from pathlib import Path
from scipy.sparse import load_npz
p=Path('../../../analysis/sorting_draft/inputs')
def read(name):return csv.DictReader(open(p/name),delimiter='\t')
genes={l[1:].split()[0]:'partial=00' in l for l in gzip.open('../P043/members.gz','rt') if l.startswith('>') and ' # ' in l}
starts={l.split()[0]:int(l.split()[17]) for l in open('../P043/allga.dom') if l[0]!='#'}
ok={g for g in genes if genes[g]}
assert len(ok)==169
for model in ['gramp','gramn']:
 ok&={r[0] for r in csv.reader(open('../P116/target.'+model),delimiter='\t') if r[2]=='Signal peptide' and r[0] in genes and 0<int(r[4])<starts[r[0]]}
mag=lambda g:g.split('::')[0]
copies=Counter(map(mag,genes))
selected={mag(g) for g in ok if copies[mag(g)]==1}
print(len(genes),len(ok),len(copies),len(selected))
excluded=set((p/'excluded_genomes.txt').read_text().split())
tax={r['genome']:tuple(r['canonical_gtdb_r232_classification'].split(';')[3:5]) for r in read('taxonomy_r232.tsv')}
ids={int(r['mag_index']):r['mag_id'] for r in read('mag_index.tsv')}
a=load_npz(p/'sample_by_mag_coverm_relative_abundance.npz').tocsr()
b=defaultdict(list)
for r in read('library_batches.tsv'):
 if r['assay']=='shotgun' and r['is_control']=='False':b[r['library_id']].append(tuple(r[k] for k in ['extraction_kit','library_kit','instrument_id','run_number','flowcell']))
groups=defaultdict(lambda:defaultdict(set))
for r in read('design.tsv'):
 x=b[r['sample_id']]
 if r['included']=='True' and len(x)==1 and all(x[0]):
  groups[int(float(r['site'])),r['trip'],x[0]][r['compartment']].add(int(float(r['sample_index'])))
seen=defaultdict(set);cells=defaultdict(lambda:[set(),set()])
for k,v in groups.items():
 if not {'Deep','Surface','RootAdjacent'}<=v.keys():continue
 for j in set(a[list(v['Deep']|v['Surface']|v['RootAdjacent'])].nonzero()[1]):
  m=ids[j]
  if m in excluded or (m in copies and m not in selected):continue
  if len(tax[m])!=2 or any(t[3:] in ('','NA') for t in tax[m]):continue
  seen[m].add(k[0])
  cells[k,tax[m]][m in selected].add(m)
eligible={m for m in seen if len(seen[m])>=10}
out=set()
for (k,(o,f)),(n,y) in cells.items():
 if n&eligible and y&eligible:
  for m in (n|y)&eligible:out.add((k[0],o,f,int(m in selected),m))
print(len(cells),len(eligible),[len(set(c)) for c in zip(*out)],Counter(i for i,m in {(i,m) for s,o,f,i,m in out}))
with open('matched.tsv','w') as h:csv.writer(h,delimiter='\t').writerows(sorted(out))
assert [len(set(c)) for c in zip(*out)]==[22,9,14,2,277]
assert len(selected)==119 and len(ok)==139
