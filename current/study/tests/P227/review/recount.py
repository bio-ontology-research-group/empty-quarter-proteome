from pathlib import Path
import csv
from collections import defaultdict

root = Path(__file__).resolve().parents[2]
orders = {r['mag']: r['order'] for r in csv.DictReader(
    (root/'P198/species.tsv').open(), delimiter='\t')}
seq = {}
for line in (root/'P226/target.fa').read_text().splitlines():
    if line.startswith('>'):
        name = line[1:]
        assert name not in seq
        seq[name] = ''
    else:
        seq[name] += line
hits = defaultdict(list)
for row in (root/'P198/independent.dom').read_text().splitlines():
    if row.startswith('#'):
        continue
    f = row.split()
    g = f[0]
    if g not in seq:
        continue
    a,b = map(int,f[17:19])
    assert f[4]=='PF02469.29' and 1<=a<=b<=len(seq[g])==int(f[2])
    if b-a+1>=80:
        hits[g].append((a,b))
assert len(hits)==100 and len(orders)==224
def signals(model):
    cuts = {}
    starts = {}
    for r in csv.reader((root/'P226'/('target.'+model)).open(), delimiter='\t'):
        g = r[0]
        if g not in hits:
            continue
        if r[2]=='Signal peptide':
            assert g not in cuts and int(r[3])==1
            cuts[g] = int(r[4])
        else:
            assert r[2]=='Chain' and int(r[4])==len(seq[g]) and g not in starts
            starts[g] = int(r[3])
    assert starts=={g:cuts.get(g,0)+1 for g in hits}
    return {g for g in cuts if 0<cuts[g]<min(hits[g])[0]}
joint = signals('gramn') & signals('gramp')
short = {g for g in joint if len(hits[g])==1 and len(seq[g])-hits[g][0][1]<=8}
def species(genes):
    return {g.split('::')[0] for g in genes}
assert species(hits)<=orders.keys() and len(species(hits))==81
pos, both = species(joint), species(short)
assert len(pos)==71
print('proteins',len(short),len(joint),'species',len(both),len(pos),len(orders),'orders',len({orders[m] for m in both}))
for order in sorted(set(orders.values())):
    keep = {m for m in pos if orders[m]!=order}
    print(order,len(keep & both),len(keep))
