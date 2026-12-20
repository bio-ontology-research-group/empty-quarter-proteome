from collections import Counter, defaultdict
from fractions import Fraction
from statistics import mean
import csv, sys
print(sys.version)
def load(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))
def mixed(vals):
    return set(vals)=={0,1}
assert mixed([1,0]) and not mixed([0,0]) and not mixed([1])
def rate(vals):
    return Fraction(sum(vals), len(vals))
data=load('tests/P062/results.tsv')
tax={r['genome']:r for r in load('../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
calls={r['gene']:r['partial'] for r in load('tests/P044/calls.tsv')}
assert len(data)==len(calls) and set(calls)=={r['gene'] for r in data}
copies=Counter(r['g'] for r in data)
full,high=defaultdict(list),defaultdict(list)
for r in data:
    g=r['g']
    t=tax[g]
    o=t['canonical_gtdb_r232_classification'].split(';')[3]
    keep=copies[g]==1 and calls[r['gene']]=='00' and len(o)>3
    h=float(t['checkm_completeness'])>=90 and float(t['contamination'])<=5
    assert (o,str(keep),str(h))==(r['order'],r['use'],r['hq'])
    assert r['pair'] in ('True','False')
    if keep:
        full[o].append(int(r['pair']=='True'))
        if h:
            high[o].append(full[o][-1])
for group in [full,high]:
    print('pairs, bins, orders, mixed',sum(map(sum,group.values())),sum(map(len,group.values())),len(group),sum(map(mixed,group.values())))
for o in sorted(full):
    x,y=full[o],high.get(o,[])
    print(o,sum(x),len(x),sum(y),len(y),rate(y)-rate(x) if y else '-')
a,b,c=[mean(rate(group[o]) for o in orders) for group,orders in [(full,full),(full,high),(high,high)]]
for v in [a,b,c,b-a,c-b]:
    print(v,float(v)*100)
d={o:rate(high[o])-rate(full[o]) for o in high}
loo=[mean(v for k,v in d.items() if k!=o) for o in d]
print('loo pp',100*float(min(loo)),100*float(max(loo)))
