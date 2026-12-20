from pathlib import Path
import gzip,csv,platform
from collections import Counter
p=Path(__file__).resolve().parents[4]/'analysis'
i=p/'sorting_draft/inputs'
def read(f):
 with f.open() as s: yield from csv.DictReader(s,delimiter='\t')
def rows(name):
 with gzip.open(i/(name+'.tsv.gz'),'rt') as s:
  for line in s: yield line.rstrip('\n').split('\t')
rod='ko:K02392'
q='ko:K02420'
def matches(keys,ann):
 return {g for g in keys if ann[g]==rod}
assert matches(['a','a','b','c'],dict(a=rod,b=q,c=rod+','+q))=={'a'}
print('toy passed',platform.python_version())
tax={x['genome']:x['canonical_gtdb_r232_classification'].split(';')[3] for x in read(i/'taxonomy_r232.tsv')}
quality={x['mag']:(x['completeness'],x['contamination']) for x in read(i/'genome_traits.tsv')}
universe=set(tax)-set((i/'excluded_genomes.txt').read_text().split())
assert len(universe)==5437
mark={x['family']:x['ko'] for x in read(p/'revision/biology/results/figure3d_source_rows.tsv') if x['analysis']=='original' and x['cog']=='N' and x['variable'] in ['RS','RD'] and x['direction']=='+'}
assert len(mark)==18
ann={}
places=Counter()
columns=Counter()
for r in rows('og_annot'):
 if r[0]=='og':continue
 assert r[0] not in ann
 ann[r[0]]=r[4]
 columns.update(j for j,v in enumerate(r) if v.startswith('ko:'))
 if 'K02392' in str(r):places.update((j,v) for j,v in enumerate(r) if 'K02392' in v)
print('KO positions',columns,'K02392',places)
print('keys',len(ann),'missing KO',sum(k in ('','-','NA') for k in ann.values()))
assert all(ann[k]==v for k,v in mark.items() if v in [q,rod])
target=matches(ann,ann)
seen=set()
calls={}
for f,_,s in rows('og_by_species'):
 assert f not in seen
 seen.add(f)
 if f in mark or f in target:
  ids=s.split(',')
  assert len(set(ids))==len(ids) and set(ids)<=tax.keys()
  calls[f]=universe.intersection(ids)
print('annotation only',len(ann.keys()-seen),'species only',len(seen-ann.keys()),'target families',len(target),'unmapped',len(target-seen))
print("n_genera mapped",Counter(r[2] for r in rows("og_annot") if r[0] in target & seen))
print("n_genera unmapped",Counter(r[2] for r in rows("og_annot") if r[0] in target-seen))
assert set(mark)<=seen
target.intersection_update(seen)
rare,common=sorted(matches(mark,ann),key=lambda f:len(calls[f]))
fli,=[f for f in mark if mark[f]==q]
left=calls[fli]-calls[rare]
assert list(map(len,[calls[rare],calls[common],calls[fli],left]))==[38,520,59,24]
def get(g):
 other=sorted(f for f in target-mark.keys() if g in calls[f])
 a,b=quality[g]
 good='unknown' if {a,b}&{'','NA'} else str(float(a)>=90 and float(b)<5)
 return tax[g],good,('both' if other else 'common') if g in calls[common] else ('other' if other else 'neither'),','.join(other)
with open(Path(__file__).with_name('records.tsv'),'w') as stream:
 for g in sorted(left):print(g,*get(g),sep='\t',file=stream)
def stats(gs):
 c=Counter(get(g)[2] for g in gs)
 print(len(gs),len(gs)-c['neither'],c)
stats(left)
for o in sorted({tax[g] for g in left}):
 print(o);gs={g for g in left if tax[g]==o};stats(gs);stats(left-gs)
for h in ('True','False','unknown'):
 print('quality',h);stats({g for g in left if get(g)[1]==h})
