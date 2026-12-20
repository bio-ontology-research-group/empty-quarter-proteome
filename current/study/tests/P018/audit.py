import csv,gzip,sys
from pathlib import Path
D=Path('../analysis')
S=D/'sorting_draft'
R=D/'revision'
def rows(p):
 return csv.DictReader((gzip.open if p.suffix=='.gz' else open)(p,'rt'),delimiter='\t')
def overlap(a,b,n):
 assert len(a&b)==n
overlap({1,2},{2,3},1)
try: overlap({1,2},{2,3},2)
except AssertionError: print('false intersection rejected',sys.version)
else: raise ValueError()
keys={r['family']:r['ko'][3:] for r in rows(R/'biology/results/hydrogenase_alias_evidence.tsv')}
assert len(keys)==5
for r in rows(S/'inputs/og_annot.tsv.gz'):
 if r['og'] in keys:
  assert r['cog']=='ko:'+keys[r['og']]
  print(r['og'],r['cog'],r['ko'],r['desc'])
for p in [S/'results/habitat_marker_candidates.tsv.gz']+[R/f'batch/results/robust_full_{v}.tsv.gz' for v in ['RS','RD','DS']]:
 for r in rows(p):
  if r['family'] not in keys: continue
  prefix='rp_' if 'rp_q' in r else ''
  if all(float(r[x+'q'])<.05 and float(r[x+'t'])<0 for x in ('screen_','tree_',prefix)):
   print(p.name,keys[r['family']],r.get('variable',r.get('contrast')),r[prefix+'q'])
sets={}
for l in gzip.open(S/'inputs/og_by_species.tsv.gz','rt'):
 k,d,s=l.strip().split('\t')
 if k in keys:
  a=s.split(',')
  assert len(a)==len(set(a))
  sets[keys[k]]=set(a)
tax={r['genome']:r for r in rows(S/'inputs/taxonomy_r232.tsv')}
assert set.union(*sets.values())<=tax.keys()
for scope,g in [('all',set(tax)),('quality',{i for i,r in tax.items() if float(r['checkm_completeness'])>=90 and float(r['contamination'])<=5})]:
 a=sets['K04653']&g
 for k,b in sorted(sets.items()):
  b=b&g
  orders={tax[i]['canonical_gtdb_r232_classification'].split(';')[3] for i in a-b}
  print(scope,k,len(a),len(b),len(a&b),len(a-b),len(orders-{'o__'}))
a=sets['K04653']
g={r['mag'] for r in rows(S/'inputs/genome_traits.tsv') if float(r['completeness'])>=90 and float(r['contamination'])<=5}
print('quality changes',g.symmetric_difference({i for i,r in tax.items() if float(r['checkm_completeness'])>=90 and float(r['contamination'])<=5})&a)
typed={r['genome'] for r in rows(S/'results/shortlist/hydrogenase_typed_genes.tsv.gz') if r['class']=='1l' and keys.get(r['family'])=='K06281'}
assert typed<=sets['K06281']
for z in [a,a&g]:
 print('screen quality',len(z),len(z&sets['K06281']),len(typed),len(z&typed))
