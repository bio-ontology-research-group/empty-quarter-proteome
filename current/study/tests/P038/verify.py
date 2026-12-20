import csv,collections
from pathlib import Path
p=Path('../analysis/sorting_draft/inputs')
def read(f):return csv.DictReader(open(f),delimiter='\t')
skip=set(open(p/'excl_pass90.txt').read().split())
q={r['mag'] for r in read(p/'q4_species_pref.tsv') if int(r['km_all_nsite'])>=10 and r['km_all'] not in ('NA','nan','')}
c=collections.defaultdict(set)
for r in read('tests/P036/calls.tsv'):
 if r['rev']=='0':c[r['id'].split('::')[0]].add(r['label'])
print(sum(len(x)==2 for x in c.values()))
d=collections.defaultdict(set)
for r in read(p/'taxonomy_r232.tsv'):
 g=r['genome']
 k=r['canonical_gtdb_r232_classification'].split(';')[5]
 if g in q-skip and k!='g__':d[k].add(tuple(sorted(c[g])))
for i in ('M32','M33'):
 a=sorted(k for k,v in d.items() if () in v and (i,) in v)
 print(i,len(a),a)
