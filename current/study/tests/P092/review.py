"""Independent exact arithmetic replay from P058 neighbourhoods."""
from pathlib import Path
import gzip, csv
from collections import Counter, defaultdict
from fractions import Fraction
from statistics import mean

root = Path(__file__).resolve().parents[2]
with open(root.parent/'analysis/sorting_draft/inputs/taxonomy_r232.tsv') as f:
    taxonomy = {r['genome']: r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(f, delimiter='\t')}
contigs = defaultdict(dict)
with gzip.open(root/'tests/P058/window.gz','rt') as f:
    for line in f:
        row = line.rstrip('\n').split('\t')
        block = contigs[tuple(row[:2])]
        i = int(row[2])
        assert i not in block
        block[i] = row

def neighbour(block, i):
    anchor = block[i]
    n = block[i + {'+':1,'-':-1}[anchor[5]]]
    if n[5] == anchor[5] and n[14] == 'Usp':
        assert n[7] not in ('','-')
        return n[7]
    return None

mock = {k: ['']*15 for k in range(3)}
for k in mock:
    mock[k][5] = '-'
    mock[k][7] = str(k)
    mock[k][14] = 'Usp'
assert neighbour(mock,1)=='0'
mock[0][5] = '+'
assert neighbour(mock,1) is None

pairs = defaultdict(lambda:[[],[]])
for (g,c),block in contigs.items():
    for i,r in block.items():
        if r[11]!='COG0659' or r[14]!='STAS,Sulfate_transp' or r[7] in ('','-'):
            continue
        if set(range(i-2,i+3)) <= block.keys() and taxonomy.get(g) not in (None,'o__',''):
            side = int(r[7]!='V45PRr1__self_SemiBin_488::V45PRr1_161295_16')
            pairs[g][side].append(neighbour(block,i))

weights = defaultdict(list)
counts = defaultdict(Counter)
totals = [Counter(),Counter()]
for g,(a,b) in pairs.items():
    if not a or not b:
        continue
    order = taxonomy[g]
    counts[order].update(filter(None,a))
    delta = Counter()
    for side,genes in enumerate([a,b]):
        totals[side].update(genes)
        for family in filter(None,genes):
            delta[family] += Fraction((-1)**side,len(genes))
    weights[order].append(delta)
assert len(weights)==39 and sum(map(len,weights.values()))==197
assert [(sum(d.values())-d[None],sum(d.values())) for d in totals]==[(87,207),(1,247)]
def select(d):
    return min(d,key=lambda f:(-d[f],f))
pooled = sum(counts.values(),Counter())
top = select(pooled)
print(totals,top)
held = {o:select(pooled-counts[o]) for o in weights}
print(Counter(held.values()))
results = []
for o,ds in weights.items():
    results.append([mean(sum(d.values()) for d in ds),mean(d[top] for d in ds),
                    mean(sum(d.values())-d[top] for d in ds),mean(d[held[o]] for d in ds)])
overall = mean(r[0] for r in results)
for col in zip(*results):
    print(float(mean(col)),float(mean(col)/overall),sum(v>0 for v in col),sum(v<0 for v in col))
# A count leader need not be the largest contributor under order weighting.
shares = {f:mean(mean(d[f] for d in ds) for ds in weights.values())/overall for f in pooled}
assert sum(shares.values()) == 1
print(max(shares,key=shares.get),float(max(shares.values())))
