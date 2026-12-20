import csv,gzip,collections
from pathlib import Path
p=Path('../analysis/sorting_draft/inputs')
def count(rows,car,skip):
 d=collections.defaultdict(lambda:[0,0])
 for g,t in rows:
  if g not in skip and t.split(';')[5]!='g__':d[t.split(';')[5]][g in car]+=1
 return {k:v for k,v in d.items() if v[1]}
assert count([('a',';;;;;g__A'),('b',';;;;;g__A')],{'a'},set())=={'g__A':[1,1]}
assert not count([('a',';;;;;g__')],{'a'},set())
car=set(next(l for l in gzip.open(p/'og_by_species.tsv.gz','rt') if l.startswith('V60PRr2__self_SemiBin_455::V60PRr2_1357267_35\t')).strip().split('\t')[2].split(','))
assert len(car)==74
rows=[(r['genome'],r['canonical_gtdb_r232_classification']) for r in csv.DictReader(open(p/'taxonomy_r232.tsv'),delimiter='\t')]
for skip in [set(),set((p/'excl_pass90.txt').read_text().splitlines())]:
 d=count(rows,car,skip)
 print(len(skip),len(car-skip),len(d),sum(min(v)>0 for v in d.values()),d)
