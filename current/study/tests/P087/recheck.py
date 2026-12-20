"""Run from research root with python3."""
from pathlib import Path
from collections import Counter, defaultdict
import gzip, hashlib
import numpy as np

digest, source = Path('tests/P086/freeze').read_text().splitlines()[-1].split()
source = Path(source)
assert hashlib.sha256(source.read_bytes()).hexdigest() == digest
inputs = source.parents[2] / 'inputs'
order = {row.split()[0]: row.strip().split(';')[3] for row in
         (inputs/'taxonomy_r232.tsv').read_text().splitlines()[1:]}
skip = set((inputs/'excl_pass90.txt').read_text().split())
marker = next(line.split('\t')[0] for line in
              (source.parent/'shortlist_unassigned_literature.tsv').read_text().splitlines()
              if 'ASRT PF07100' in line)
data = defaultdict(lambda: defaultdict(dict))
with gzip.open(source, 'rt') as rows:
    for row in rows:
        if not row.startswith(marker+'\t'):
            continue
        _, g, c, focal, offset, i, start, end, strand, *rest = row.split('\t')
        window = data[g][c, focal]
        d = int(i)-int(focal)
        assert d == int(offset) and d not in window
        window[d] = (int(start), strand, rest[6])
print(len(data), Counter(map(len,data.values())))
cases = Counter()
arms = {'ko:K05343':1, 'ko:K00156':-2}
counts = {k:defaultdict(Counter) for k in arms}
for g, loci in data.items():
    if len(loci)!=1:
        cases['multi']+=1
        continue
    w, = loci.values()
    if not set(range(-2,3)) <= w.keys():
        cases['short']+=1
        continue
    if order[g]=='o__':
        cases['unknown']+=1
        continue
    cases['full']+=1
    _, anchor, _ = w[0]
    hits=[]
    for ko, prediction in arms.items():
        positions = [d for d in range(-2,3) if d and w[d][2]==ko]
        cases[ko,len(positions)]+=1
        if len(positions)!=1: continue
        d, = positions
        assert (w[d][0]>w[0][0]) == (d>0)
        relative = d if anchor=='+' else -d
        same = anchor==w[d][1]
        hit = relative==prediction and same
        hits.append(hit)
        counts[ko][order[g]].update(n=1, hit=hit, mirror=same and relative==-prediction,
                                    passed=g not in skip, good=hit and g not in skip)
    if len(hits)==2: cases['both',all(hits)]+=1
assert cases['both',True] == cases['both',False] == 0
print(cases)
for ko, blocks in counts.items():
    total=sum(blocks.values(),Counter())
    values=np.array([[blocks[o]['hit'],blocks[o]['n']] for o in sorted(blocks)])
    draws=values[np.random.default_rng(87).integers(len(values),size=(20000,len(values)))].sum(axis=1)
    omitted=values.sum(axis=0)-values
    print(ko,len(blocks),total,np.quantile(draws[:,0]/draws[:,1],.0125),
          min(omitted[:,0]/omitted[:,1]),blocks)
