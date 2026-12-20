"""Reconstruct the feasibility counts from P058 windows and catalogue calls."""
import csv
import gzip
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path

def records(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter='\t')

def genes(path):
    with gzip.open(path, 'rt') as f:
        for line in f:
            a = line.rstrip('\n').split('\t')
            yield (a[0], a[1], int(a[2])), a

def maximum(edges):
    # Enumerate assignments, allowing each order to be skipped.
    by_order = defaultdict(set)
    for o, k in edges:
        by_order[o].add(k)
    choices = sorted(by_order.values(), key=len)
    @cache
    def best(i, used):
        if i == len(choices):
            return 0
        scores = [best(i+1, used)]
        for k in choices[i] - used:
            scores.append(1 + best(i+1, used | {k}))
        return max(scores)
    return best(0, frozenset())

order = {r['genome']: r['canonical_gtdb_r232_classification'].split(';')[3]
         for r in records('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
exclude = set(Path('../P094/genomes').read_text().split())
windows = dict(genes('../P058/window.gz'))
m125 = 'V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
copies = Counter(g for (g,c,i), a in windows.items() if a[7] == m125)
hits = {}
for (g,c,i), a in windows.items():
    if a[7] != m125 or g in exclude or order[g] == 'o__':
        continue
    j = i + {'+':1, '-':-1}[a[5]]
    b = windows.get((g,c,j))
    if b and b[5] == a[5] and b[14] == 'Usp':
        full = all((g,c,t) in windows for t in range(i-2,i+3))
        strict = a[11] == 'COG0659' and a[14] == 'STAS,Sulfate_transp'
        hits[g,c,j] = (b[7], full and strict and copies[g] == 1)
calls = list(genes('calls.gz'))
assert len(dict(calls)) == len(calls)
assert all(dict(calls)[key] == windows[key] for key in hits)
counts = Counter((loc[0], a[7]) for loc,a in calls)
linked = {(g,k) for (g,c,j),(k,_) in hits.items()}
controls = defaultdict(set)
for (g,k), n in counts.items():
    if n == 1 and g not in exclude and (g,k) not in linked:
        controls[order[g],k].add(g)
print(len(calls),len(counts),sum(n>1 for n in counts.values()))
for name in ['primary','expanded']:
    raw = [(g,k) for (g,c,j),(k,ok) in hits.items() if ok or name == 'expanded']
    targets = Counter((order[g],k) for g,k in raw if counts[g,k] == 1)
    expected = {(o,k): (n,len(controls[o,k]),','.join(sorted(controls[o,k]))) for (o,k),n in targets.items()}
    observed = {(r['order'],r['family']): (int(r['targets']),int(r['controls']),r['ids']) for r in records(name+'.tsv')}
    assert expected == observed
    edges = [e for e in targets if controls[e]]
    print(name,len(raw),sum(targets.values()),len(targets),len(edges),
          len(set(o for o,k in edges)),len(set(k for o,k in edges)),maximum(edges))
