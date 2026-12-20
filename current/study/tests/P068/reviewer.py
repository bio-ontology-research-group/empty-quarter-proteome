"""Independent audit from revision tables. Run with Python 3 from any directory."""
from pathlib import Path
from collections import defaultdict, Counter
import csv
import gzip

root = Path(__file__).resolve().parents[3] / 'analysis/revision'

def rows(path):
    with gzip.open(root / path, 'rt') as stream:
        yield from csv.DictReader(stream, delimiter='\t')

selected = defaultdict(set)
categories = {}
for r in rows('biology/evidence/marker_calls.tsv.gz'):
    if (r['analysis'] == 'original' and r['variable'] in ('RS','RD')
            and r['direction'] == '+' and r['class_release'] == 'assigned'
            and len(r['cog']) == 1 and r['cog'] != 'S'):
        f = r['family']
        assert categories.setdefault(f,r['cog']) == r['cog']
        assert r['variable'] not in selected[f]
        selected[f].add(r['variable'])

results = {}
for contrast in ('RS','RD'):
    for r in rows(f'batch/results/robust_full_{contrast}.tsv.gz'):
        key = (r['family'], contrast)
        if key[0] in selected and contrast in selected[key[0]]:
            assert r['contrast'] == contrast and key not in results
            results[key] = r

def passes(f, c, prefix, adjusted=False):
    row = results.get((f,c), {})
    def value(column):
        try:
            return float(row.get(prefix+column,'nan'))
        except ValueError:
            return float('nan')
    return value('t') > 0 and (not adjusted or value('q') < .05)

tests = ['screen_', 'tree_', '']
for target in [True,False]:
    families = [f for f in selected if (categories[f]=='N') == target]
    pairs = [(f,c) for f in families for c in sorted(selected[f])]
    print('N' if target else 'Others',len(families),'families',Counter(c for f,c in pairs),
          'missing',sum(k not in results for k in pairs))
    for key in pairs:
        if key not in results:
            print("Missing",key)
    for t in tests:
        print(t, "failed sign values", [results.get((f,c),{}).get(t+"t") for f,c in pairs if not passes(f,c,t)])
    for adjusted in [False,True]:
        for subset in [[t] for t in tests]+[tests]:
            print('adjusted' if adjusted else 'sign',subset,
                  sum(all(passes(f,c,t,adjusted) for t in subset for c in selected[f]) for f in families),
                  'families',sum(all(passes(f,c,t,adjusted) for t in subset) for f,c in pairs),'rows')
    if target:
        for f,c in pairs:
            print(f,c,*(round(float(results.get((f,c),{}).get(t+'t','nan')),3) for t in tests))
