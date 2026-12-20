"""Reconstruct the primary paired comparison using interval intersections."""
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

import numpy as np

root = Path(__file__).resolve().parents[3]
data = root / 'tests/P059'
with (root.parent / 'analysis/sorting_draft/inputs/taxonomy_r232.tsv').open() as f:
    taxonomy = {r['genome']: r['canonical_gtdb_r232_classification'].split(';')[3]
                for r in csv.DictReader(f, delimiter='\t')}
windows = defaultdict(dict)
with (data / 'loci').open() as f:
    for r in csv.DictReader(f, delimiter='\t'):
        w = windows[r['genome'], r['contig'], int(r['focal_index'])]
        i = int(r['index'])
        assert i not in w and i == int(r['focal_index']) + int(r['offset'])
        w[i] = r
proteins = {}
with gzip.open(data / 'members.gz', 'rt') as f:
    for line in f:
        if line.startswith('>'):
            gene, left, right, strand, attrs = line[1:].strip().split(' # ')
            assert gene not in proteins
            proteins[gene] = [int(left), int(right), int(strand),
                              dict(item.split('=', 1) for item in attrs.split(';')), '']
        else:
            proteins[gene][-1] += line.strip()

def score(intervals):
    return tuple(int(min(b,d) - max(a,c) + 1 in (1,4))
                 for (a,b),(c,d) in zip(intervals, intervals[1:]))

test = [(1,30),(31,60),(57,86)]
assert score(test) == score([(100-b,100-a) for a,b in test]) == (0,1)
assert score([(1,30),(30,59),(58,87)]) == (1,0)

counts = Counter()
bins = defaultdict(list)
for (g,contig,i), w in windows.items():
    direction = {'+':1, '-':-1}[w[i]['strand']]
    if any(j not in w for j in [i-direction, i-2*direction]):
        continue
    rows = [w[i-direction*k] for k in (2,1,0)]
    if [r['pfam'] for r in rows[:2]] != ['HTH_20,HTH_5,Rhodanese','Lactamase_B,Rhodanese']:
        continue
    if any(r['strand'] != w[i]['strand'] for r in rows):
        continue
    triple = [proteins[r['gene']] for r in rows]
    if any(p[3]['partial'] != '00' or set(p[4].rstrip('*')) - set('ACDEFGHIKLMNPQRSTVWY') for p in triple):
        continue
    for r,(a,b,s,attrs,seq) in zip(rows,triple):
        assert (a,b,s) == (int(r['start']),int(r['end']),direction)
        assert b-a+1 == 3*(len(seq.rstrip('*'))+1)
        assert attrs['start_type'] in ('ATG','GTG','TTG')
    assert taxonomy[g].startswith('o__') and len(taxonomy[g]) > 3
    x,y = score([p[:2] for p in triple])
    counts[x,y] += 1
    bins[g].append(y-x)
orders = defaultdict(list)
for g,values in bins.items():
    orders[taxonomy[g]].append(mean(values))
d = np.array([mean(orders[o]) for o in sorted(orders)])
loo = (d.sum()-d)/(len(d)-1)
boot = np.random.default_rng(178).choice(d,(10000,len(d))).mean(axis=1)
print(counts, len(bins),len(d),Counter(np.sign(d)))
print(d.mean(),loo.min(),loo.max(),np.percentile(boot,[2.5,97.5]))
