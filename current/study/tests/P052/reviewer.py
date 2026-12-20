"""Recompute the equal-genome contrast directly from the extracted rows."""
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction
from gzip import open as gzopen
from pathlib import Path
from statistics import mean

here = Path(__file__).resolve().parent
with (here.parent / 'P050/audit.tsv').open() as f:
    audit = {row['gene']: row for row in DictReader(f, delimiter='\t')}
assert len(audit) == 52
order = {row['genome']: row['order'] for row in audit.values()}
calls = {}
targets = {}
with gzopen(here / 'bins.gz', 'rt') as f:
    for row in f:
        fields = row.rstrip('\n').split('\t')
        genome, contig, index, _, _, strand, gene, family = fields[:8]
        cog = fields[11]
        key = genome, contig, int(index)
        assert key not in calls
        calls[key] = strand, cog
        if gene in audit or cog == 'COG3795':
            assert gene not in targets and strand in ('+', '-')
            targets[gene] = key, strand, family, cog
assert audit.keys() <= targets.keys()
focal_families = {targets[g][2] for g in audit}
print('focal annotations', Counter(targets[g][3] for g in audit))
stats = defaultdict(lambda: [Counter(), Counter()])
for gene, ((g, c, i), strand, family, cog) in targets.items():
    focal = gene in audit
    assert focal == (family in focal_families)
    step = {'+': 1, '-': -1}[strand]
    neighbor = calls.get((g, c, i + step))
    if neighbor is None:
        status = 'unobserved'
    elif neighbor[0] != strand:
        status = 'opposite'
    elif neighbor[1] == 'COG4941':
        status = 'pair'
    else:
        status = 'other'
    if focal:
        assert audit[gene]['next'] == status and audit[gene]['genome'] == g
        assert int(audit[gene]['direction']) == step
    stats[g][int(not focal)][status] += 1
assert set(stats) == set(order)

def fraction(counts, impute=None):
    n = sum(counts.values())
    if impute is None:
        return Fraction(counts['pair'], n - counts['unobserved'])
    return Fraction(counts['pair'] + impute * counts['unobserved'], n)

eligible = {g for g, (_, b) in stats.items() if b}
observed = {}
lower = {}
for g in sorted(eligible):
    a, b = stats[g]
    lower[g] = fraction(a, 0) - fraction(b, 1)
    if all(sum(x.values()) > x['unobserved'] for x in (a, b)):
        observed[g] = fraction(a) - fraction(b)
for name, data in [('observed', observed), ('lower', lower)]:
    print(name, len(data), mean(data.values()), float(mean(data.values())) * 100)
    for k in (0, 1):
        print(sum((stats[g][k] for g in data), Counter()))
    for o in sorted({order[g] for g in data}):
        inside = [v for g, v in data.items() if order[g] == o]
        outside = [v for g, v in data.items() if order[g] != o]
        print(o, len(inside), float(mean(inside))*100, float(mean(outside))*100)
print('lower on observed set', float(mean(lower[g] for g in observed))*100)
print('signs', Counter((v > 0) - (v < 0) for v in observed.values()))
