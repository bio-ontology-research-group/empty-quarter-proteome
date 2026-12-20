"""Rebuild paired-site eligibility from raw detections, without fitting any effects."""
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import load_npz

base = Path(__file__).resolve().parents[4] / 'analysis'
inputs = base / 'sorting_draft/inputs'
revision = base / 'revision'

def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter='\t')

def mixed(eligible, carriers, ranks):
    positive = {ranks[g] for g in eligible & carriers}
    negative = {ranks[g] for g in eligible - carriers}
    return len(positive & negative)

toy = dict(zip('abcdef','AABBCC'))
assert mixed(set(toy), set('abef'), toy) == 0
assert mixed(set(toy), set('ace'), toy) == 3
assert mixed(set('abcde'), set('ace'), toy) == 2

def rank(line):
    labels = line.split(';')[:5]
    return next((v for v in reversed(labels) if v[3:] not in ('','NA')), 'none')

groups = {r['genome']:rank(r['canonical_gtdb_r232_classification'])
          for r in rows(inputs/'taxonomy_r232.tsv')}
quality = {r['mag'] for r in rows(inputs/'genome_traits.tsv')
           if r['completeness'] not in ('','NA') and math.isfinite(float(r['completeness']))
           and float(r['completeness']) >= 0}
excluded = set((inputs/'excluded_genomes.txt').read_text().split())
soil = set(groups) - excluded
assert len(soil) == 5437 and len(excluded) == 1
contrasts = defaultdict(set)
ko = {}
for r in rows(revision/'biology/results/figure3d_source_rows.tsv'):
    if (r['analysis']=='original' and r['cog']=='N' and r['direction']=='+'
            and r['variable'] in ('RS','RD')):
        contrasts[r['family']].add(r['variable'])
        ko[r['family']] = r['ko']
calls = {}
with gzip.open(inputs/'og_by_species.tsv.gz','rt') as stream:
    for line in stream:
        f, _, species = line.rstrip('\n').split('\t')
        if f in ko:
            ids = species.split(',')
            assert len(ids)==len(set(ids)) and set(ids)<=groups.keys() and f not in calls
            calls[f] = set(ids) & soil
flgg = [calls[f] for f in ko if ko[f]=='ko:K02392']
assert sorted(map(len,flgg)) == [38,520] and calls.keys()==ko.keys()
omit = min(flgg,key=len)
targets = sorted(f for f in ko if ko[f]!='ko:K02392')
assert len(targets)==16

samples = {r['sample_id']:r for r in rows(inputs/'design.tsv') if r['included']=='True'}
columns = {int(r['mag_index']):r['mag_id'] for r in rows(inputs/'mag_index.tsv')}
a = load_npz(inputs/'sample_by_mag_coverm_relative_abundance.npz').tocsr()
assert np.isfinite(a.data).all() and set(columns.values())==set(groups)
assert set(columns)==set(range(a.shape[1]))
hits = defaultdict(lambda:defaultdict(set))
for unit in rows(revision/'batch/results/matched_units.tsv'):
    c = unit['contrast']
    if c not in ('RS','RD'):
        continue
    for side, compartment in [('left','RootAdjacent'), ('right',{'RS':'Surface','RD':'Deep'}[c])]:
        libs = unit[side+'_libraries'].split(',')
        assert len(libs)==int(unit['n_'+side])
        for lib in libs:
            r = samples[lib]
            assert r['compartment']==compartment and r['trip']==unit['visit']
            assert float(r['site'])==int(unit['site'])
            hits[c,unit['exact']][unit['site']].update(a.getrow(int(r['sample_index'])).indices)
assert (a.data>0).all()
eligible = {}
for key, sites in sorted(hits.items()):
    counts = np.zeros(len(columns),dtype=int)
    for seen in sites.values():
        counts[list(seen)] += 1
    eligible[key] = {columns[i] for i in np.flatnonzero(counts>=10)} & soil & quality
    print(key,'sites',len(sites),'eligible',len(eligible[key]),'remaining',len(eligible[key]-omit))
print('family ko contrast exact soil remaining eligible_carriers_before after mixed_before after')
catalogue, strata = set(), set(targets)
for f in targets:
    before = calls[f]
    after = before - omit
    if len(after)>=20:
        catalogue.add(f)
    for c in sorted(contrasts[f]):
        for exact in ('False','True'):
            pool = eligible[c,exact]
            old = mixed(pool,before,groups)
            new = mixed(pool-omit,after,groups)
            assert old>=3 and len(before)>=20 and new<=old
            if new<3:
                strata.discard(f)
            print(f,ko[f],c,exact,len(before),len(after),len(pool&before),len(pool&after),old,new)
print('catalogue', sorted(catalogue),'strata across all designs',sorted(strata),'both',sorted(catalogue & strata))
assert len(catalogue & strata)<9
