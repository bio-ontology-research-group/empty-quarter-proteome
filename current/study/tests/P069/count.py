import gzip,csv,sys
from pathlib import Path
from collections import Counter,defaultdict
base=Path('../analysis')
b=base/'revision/biology'
def rows(p):
 return csv.DictReader((gzip.open(p,'rt') if p.suffix=='.gz' else open(p)),delimiter='\t')
def overlap(a,b):
 return len(a&b),len(a-b),len(b-a)
assert overlap(set('ab'),set('bc'))==(1,1,1)
assert overlap(set('a'),set('b'))==(0,1,1)
print(sys.version)
m={r['family']:r for r in rows(b/'results/figure3d_source_rows.tsv') if r['analysis']=='original' and r['cog']=='N' and r['habitat']=='root-adjacent'}
C={r['family']:set(r['catalogue_carrier_genomes'].split(',')) for r in rows(b/'evidence/family_carriers.tsv.gz') if r['family'] in m}
T={r['genome']:r for r in rows(base/'sorting_draft/inputs/taxonomy_r232.tsv')}
assert len(m)==len(C)==18 and all(len(C[k])==int(v['catalogue_species']) and C[k]<=T.keys() for k,v in m.items())
for r in rows(b/'evidence/taxonomy.tsv.gz'):
 assert T[r['genome']]['canonical_gtdb_r232_classification']==r['canonical_gtdb_r232_classification']
A,B=sorted([C[k] for k in m if m[k]['ko']=='ko:K02392'],key=len,reverse=True)
for k,c in C.items(): print(k,m[k]['ko'],len(c),len(c&B))
for name,U in [('all',set(T)),('strict',{g for g,v in T.items() if float(v['checkm_completeness'])>=90 and float(v['contamination'])<5})]:
 a,b=A&U,B&U
 print(name,len(U), 'both Aonly Bonly',overlap(a,b))
 D=defaultdict(set)
 for g in U: D[tuple(T[g]['canonical_gtdb_r232_classification'].split(';')[:6])].add(g)
 shared=[t for t,c in D.items() if c&a and c&b and t[-1]!='g__']
 eligible=[t for t in shared if D[t]-a and D[t]-b]
 print('shared genera',len(shared),'eligible',len(eligible),len({t[:4] for t in eligible}))
 O=defaultdict(set)
 for t,c in D.items(): O[t[:4]]|=c
 print('orders',len([c for c in O.values() if c&a]),len([c for c in O.values() if c&b]))
 for t,c in sorted(O.items()):
  if c&b: print(t[-1],overlap(a&c,b&c))
 print('omit',sorted({len((a&b)-c)/len(b-c) for c in O.values() if b&c and b-c}))
