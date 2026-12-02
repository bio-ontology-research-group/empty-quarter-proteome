#!/usr/bin/env python3
"""Conserved gene neighbours counted separately in disjoint sets of lineages (m2_context.py, neighbour part).
Genera are assigned to lineage groups: two halves of whole phyla (A, B; phyla sorted by number of genera and dealt
alternately), and each of the eight largest phyla on its own. For every group: number of genera carrying each family,
and for each family its neighbours (within three genes, same contig) with the number of genera in which they are adjacent.
Usage: neighbours_by_lineage.py MASTER_DIR TAXONOMY OUT_PREFIX"""
import sys, gzip, glob, collections
MD, TAX, OUT = sys.argv[1:4]
tax = {}
for i, l in enumerate(open(TAX)):
    if i:
        f = l.rstrip('\n').split('\t'); t = f[-1].split(';'); g = t[5] if len(t) > 5 and t[5] not in ('g__', '') else 'sp:' + f[0]
        tax[f[0]] = (t[1] if len(t) > 1 else 'p__NA', g)
gen_by_phy = collections.defaultdict(set)
for m, (p, g) in tax.items(): gen_by_phy[p].add(g)
order = sorted(gen_by_phy, key=lambda p: -len(gen_by_phy[p])); half = {p: 'AB'[i % 2] for i, p in enumerate(order)}; top = set(order[:8])
with open(OUT + '.groups.tsv', 'w') as fo:
    fo.write('phylum\tgenera\thalf\town_group\n')
    for p in order: fo.write(f'{p}\t{len(gen_by_phy[p])}\t{half[p]}\t{int(p in top)}\n')
ogid = {}; names = []
def oid(r):
    i = ogid.get(r)
    if i is None: i = ogid[r] = len(names); names.append(r)
    return i
bygen = collections.defaultdict(list); og_gen = collections.defaultdict(set)
for k, fn in enumerate(sorted(glob.glob(MD + '/*.tsv.gz'))):
    by = collections.defaultdict(list)
    for l in gzip.open(fn, 'rt'):
        f = l.rstrip('\n').split('\t')
        if f[0] not in tax: continue
        i = oid(f[7]); by[(f[0], f[1])].append((int(f[2]), i)); og_gen[i].add(tax[f[0]])
    for (mag, ctg), gs in by.items():
        gs.sort(); bygen[tax[mag]].append([x[1] for x in gs])
    if k % 100 == 0: print('read', k, len(names), flush=True)
groups = ['A', 'B'] + sorted(top)
ngen = {G: collections.Counter() for G in groups}
for i, s in og_gen.items():
    for (p, g) in s:
        ngen[half[p]][i] += 1
        if p in top: ngen[p][i] += 1
tot = collections.Counter({i: len(s) for i, s in og_gen.items()}); del og_gen
pair = {G: collections.Counter() for G in groups}
for (p, g), contigs in bygen.items():
    s = set()
    for c in contigs:
        L = len(c)
        for a in range(L):
            if tot[c[a]] < 3: continue
            for b in range(max(0, a - 3), min(L, a + 4)):
                if b != a and c[b] != c[a] and tot[c[b]] >= 3: s.add((c[a], c[b]))
    pair[half[p]].update(s)
    if p in top: pair[p].update(s)
print('pairs', {G: len(v) for G, v in pair.items()}, flush=True)
with gzip.open(OUT + '.neighbours.tsv.gz', 'wt') as fo:
    fo.write('group\tog\tn_genera\tpartner\tpartner_n_genera\tn_genera_adjacent\n')
    for G in groups:
        part = collections.defaultdict(list)
        for (a, b), n in pair[G].items():
            if n >= 2: part[a].append((n, b))
        for a, ps in part.items():
            for n, b in sorted(ps, reverse=True)[:12]: fo.write(f'{G}\t{names[a]}\t{ngen[G][a]}\t{names[b]}\t{ngen[G][b]}\t{n}\n')
with gzip.open(OUT + '.genera.tsv.gz', 'wt') as fo:
    fo.write('og\tn_genera\t' + '\t'.join(groups) + '\n')
    for i, r in enumerate(names):
        if tot[i] >= 3: fo.write(r + f'\t{tot[i]}\t' + '\t'.join(str(ngen[G][i]) for G in groups) + '\n')
print('done')
