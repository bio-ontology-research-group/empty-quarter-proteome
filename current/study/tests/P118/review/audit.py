"""Run with python3 audit.py. Cached metadata from https://www.ebi.ac.uk/interpro/api/entry/{pfam/PF00027,interpro/IPR000595}/"""
from pathlib import Path
from collections import defaultdict
import csv, hashlib, json, re

here = Path(__file__).resolve().parent
def extras(field):
    domains = set(field.split(';')) - {''}
    assert 'PF06210' in domains
    return domains - {'PF06210'}

assert extras('PF06210;PF06210;') == set()
assert extras('PF06210;PF00027;PF00027;') == {'PF00027'}
def rank(lineage, level):
    labels = [x.removesuffix(' ('+level+')') for x in lineage.split(', ') if x.endswith(' ('+level+')')]
    assert len(labels) <= 1
    return next(iter(labels), None)

with (here.parent/'proteins.tsv').open() as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
assert extras(rows[0]['Pfam']) == {'PF00571','PF03448','PF05239','PF26205'}
total = int(re.search(r'^x-total-results: (\d+)', (here.parent/'coverage.txt').read_text(), re.M|re.I)[1])
assert len(rows) == len(set(r['Entry'] for r in rows)) == total
counts = defaultdict(lambda: defaultdict(list))
additional = 0
for row in rows:
    partners = extras(row['Pfam'])
    additional += bool(partners)
    for pfam in partners:
        order = rank(row['Taxonomic lineage'], 'order') or '?' + row['Entry']
        counts[pfam][order].append(row)
print(total, 'unique entries,', additional, 'with additional Pfams')
for pfam, orders in sorted(counts.items()):
    assert not any(o.startswith('?') for o in orders)
    print(pfam, sum(map(len,orders.values())), 'entries in', len(orders), 'orders')
assert [p for p in counts if len(counts[p]) >= 5] == ['PF00027']
for o, group in sorted(counts['PF00027'].items()):
    split = 'held out' if hashlib.sha256(o.encode()).digest()[0] < 64 else 'discovery'
    genera = {rank(r['Taxonomic lineage'], 'genus') for r in group} - {None}
    print(o, split, len(group), 'entries', len(genera), 'named genera')
pf, ip = [json.loads((here / (code+'.json')).read_text())['metadata'] for code in ('PF00027','IPR000595')]
assert pf['integrated'] == ip['accession'] and ip['go_terms'] is None
print(pf['name']['name'], ip['accession'], 'no GO terms')
