#!/usr/bin/env python3
"""From the master gene tables: (1) one annotation line per orthogroup, (2) conserved gene neighbours of every orthogroup
counted in genera, (3) amino-acid make-up of every protein summarised per orthogroup (water-loving, glycine-rich = hydrophilin-like)."""
import sys, os, gzip, glob, collections, multiprocessing as mp
C = '/project/empty-quarter/data/catalog'
W = '/scratch/project/work/eq-annotation'; E = f'{W}/explore'
KD = dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
DIS = set('ARGQSPEK')
tax = {}
for i, l in enumerate(open(f'{E}/taxonomy.tsv')):
    if i:
        f = l.rstrip('\n').split('\t'); t = f[3].split(';'); g = t[5] if len(t) > 5 and t[5] != 'g__' else 'sp:' + f[0]
        tax[f[0]] = (t[1] if len(t) > 1 else '-', g)
files = sorted(glob.glob(f'{E}/master/*.tsv.gz'))
def comp(seq):
    n = len(seq); 
    if not n: return None
    c = collections.Counter(seq)
    gr = sum(KD.get(a, 0) * k for a, k in c.items()) / n
    return n, gr, c['G'] / n, sum(k for a, k in c.items() if a in DIS) / n, (c['K'] + c['R'] - c['D'] - c['E']) / n
def load(fn):
    rows = [l.rstrip('\n').split('\t') for l in gzip.open(fn, 'rt')]
    return rows
# ---- pass 1: orthogroup annotation, genus counts
ogid = {}; ogname = []; og_dark = []; og_gen = []; ann = []
def oid(r, d):
    i = ogid.get(r)
    if i is None:
        i = ogid[r] = len(ogname); ogname.append(r); og_dark.append(d); og_gen.append(set()); ann.append(None)
    return i
pair = collections.Counter(); bygen = collections.defaultdict(list)
genes = {}   # protein id -> og index (only needed for the composition pass)
for fn in files:
    by = collections.defaultdict(list)
    for f in load(fn):
        i = oid(f[7], f[8]); genes[f[6]] = i
        g = tax.get(f[0], ('-', 'sp:' + f[0]))[1]; og_gen[i].add(g)
        if f[9] != '-':
            a = ann[i]
            if a is None: a = ann[i] = [collections.Counter() for _ in range(5)]
            if sum(a[0].values()) < 50:
                a[0][f[12]] += 1; a[1][f[13]] += 1; a[2][f[14]] += 1; a[3][f[15].split(',')[0]] += 1; a[4][f[15] if f[15] != '-' else f[10]] += 1
        by[(f[0], f[1])].append((int(f[2]), i, f[5]))
    for (mag, ctg), gs in by.items():
        gs.sort(); g = tax.get(mag, ('-', 'sp:' + mag))[1]
        bygen[g].append([x[1] for x in gs])
print('orthogroups', len(ogname), 'genes', len(genes), flush=True)
ngen = [len(s) for s in og_gen]; del og_gen
keep = [n >= 3 for n in ngen]
for g, contigs in bygen.items():
    s = set()
    for c in contigs:
        L = len(c)
        for a in range(L):
            if not keep[c[a]]: continue
            for b in range(max(0, a - 3), min(L, a + 4)):
                if b != a and c[b] != c[a] and keep[c[b]]: s.add((c[a], c[b]))
    pair.update(s)
print('pairs', len(pair), flush=True)
def top(c): 
    return c.most_common(1)[0][0] if c else '-'
with gzip.open(f'{E}/og_annot.tsv.gz', 'wt') as fo:
    fo.write('og\tdark\tn_genera\teggnog_og\tcog\tko\tpfam\tdesc\n')
    for i, r in enumerate(ogname):
        if ngen[i] >= 2 or og_dark[i] == '1':
            a = ann[i]; fo.write('\t'.join([r, og_dark[i], str(ngen[i])] + ([top(x) for x in a] if a else ['-'] * 5)) + '\n')
part = collections.defaultdict(list)
for (a, b), n in pair.items():
    if n >= 2: part[a].append((n, b))
with gzip.open(f'{E}/og_neighbours.tsv.gz', 'wt') as fo:
    fo.write('og\tn_genera\tpartner\tpartner_n_genera\tn_genera_adjacent\n')
    for a, ps in part.items():
        for n, b in sorted(ps, reverse=True)[:12]:
            fo.write(f'{ogname[a]}\t{ngen[a]}\t{ogname[b]}\t{ngen[b]}\t{n}\n')
del pair, part, bygen
# ---- pass 2: composition per orthogroup
S = collections.defaultdict(lambda: [0, 0.0, 0.0, 0.0, 0.0, 0, 0])
def fa(path, pref=''):
    pid = None; seq = []
    for l in open(path):
        if l[0] == '>':
            if pid: yield pid, ''.join(seq)
            pid = pref + l[1:].split()[0]; seq = []
        else: seq.append(l.strip().rstrip('*'))
    if pid: yield pid, ''.join(seq)
with gzip.open(f'{E}/hydrophilin_like_proteins.tsv.gz', 'wt') as fh:
    for pid, seq in fa(f'{C}/proteins/orthogroups/all_rep_proteins.faa'):
        i = genes.get(pid); c = comp(seq)
        if i is None or c is None: continue
        s = S[i]; s[0] += 1; s[1] += c[0]; s[2] += c[1]; s[3] += c[2]; s[4] += c[3]; h = c[1] <= -1.0 and c[2] >= 0.06; s[5] += h; s[6] += c[1] <= -1.0
        if h: fh.write(f'{pid}\t{ogname[i]}\t{og_dark[i]}\t{c[0]}\t{c[1]:.2f}\t{c[2]:.3f}\t{c[3]:.3f}\t{c[4]:.3f}\n')
with gzip.open(f'{E}/og_composition.tsv.gz', 'wt') as fo:
    fo.write('og\tdark\tn_genera\tn_prot\tlen\tgravy\tfracG\tfrac_disorder_res\tn_hydrophilin_like\tn_gravy_le_m1\n')
    for i, s in S.items():
        fo.write(f'{ogname[i]}\t{og_dark[i]}\t{ngen[i]}\t{s[0]}\t{s[1]/s[0]:.0f}\t{s[2]/s[0]:.3f}\t{s[3]/s[0]:.3f}\t{s[4]/s[0]:.3f}\t{s[5]}\t{s[6]}\n')
# isolates: hydrophilin-like proteins in cultured genomes
with gzip.open(f'{E}/hydrophilin_like_isolates.tsv.gz', 'wt') as fh:
    n = k = 0
    for pid, seq in fa('/project/empty-quarter/data/eggnog/concat.faa'):
        c = comp(seq); n += 1
        if c and c[1] <= -1.0 and c[2] >= 0.06: k += 1; fh.write(f'{pid}\t{c[0]}\t{c[1]:.2f}\t{c[2]:.3f}\t{seq}\n')
print('isolate proteins', n, 'hydrophilin-like', k)
open(f'{E}/M2_DONE', 'w').write('ok\n')
