from collections import Counter
import csv,gzip,re
from fractions import Fraction
def table(path):
 with open(path) as f: return list(csv.DictReader(f,delimiter='\t'))
calls=table('../../P044/calls.tsv')
copy=Counter(a['genome'] for a in calls)
tx={r['genome']:r for r in table('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
order={g:r['canonical_gtdb_r232_classification'].split(';')[3] for g,r in tx.items()}
use={a['genome'] for a in calls if a['partial']=='00' and copy[a['genome']]==1 and order[a['genome']][3:]}
ids={a['gene'] for a in calls}
seen=set()
n=set()
o=set()
with gzip.open('../../P062/genes.gz','rt') as f:
 for row in csv.reader(f,delimiter='\t'):
  g=row[0]
  labels=set(re.findall(r'K\d+',row[13]))
  if row[6] in ids:seen.add(row[6])
  if 'K00404' in labels:n.add(g)
  if 'K00405' in labels and row[6] not in ids:o.add(g)
assert seen==ids
a=use-n
hq={g for g in a if float(tx[g]['checkm_completeness'])>=90 and float(tx[g]['contamination'])<=5}
print('eligible, N+, N-, separate O among N-, HQ N-, HQ separate O', len(use),len(n&use),len(a),len(a&o),len(hq),len(hq&o))
total=Counter(order[g] for g in a)
pos=Counter(order[g] for g in a&o)
ratios=[Fraction(pos[k],total[k]) for k in sorted(total)]
print('orders, equal-weight mean',len(total),sum(ratios)/len(total))
loo=[(sum(ratios)-v)/(len(ratios)-1) for v in ratios]
print('drop one',min(loo),max(loo))
print('O among N+',len(n&use&o))
print(sorted(a&o))
