#!/usr/bin/env python3
"""Share of hydrophilic, glycine-rich proteins (grand average of hydropathy <= -1 and glycine >= 6%) per genome,
for the genome sets of the thermostability protein shards (desert catalogue, public soil genome sets, references).
Usage: hydrophilic_by_genome.py <shard dir> <out.tsv> [nproc]. Proteins are consecutive in the order of the
per-shard genome table. Columns: counts of all proteins and of hydrophilic glycine-rich proteins in three
length classes (<100, 100-199, >=200 residues), and counts of proteins with hydropathy <= -1 alone."""
import sys, gzip, glob, os, collections, multiprocessing as mp
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
def seqs(fn):
    s = []
    for l in gzip.open(fn, 'rt'):
        if l[0] == '>':
            if s: yield ''.join(s)
            s = []
        else: s.append(l.strip())
    if s: yield ''.join(s)
def one(fn):
    gt = fn.replace('.faa.gz', '.genomes.tsv'); plan = [l.rstrip('\n').split('\t') for l in open(gt)][1:]
    it = seqs(fn); out = []
    for g, uni, st, n in plan:
        a = [0] * 9
        for _ in range(int(n)):
            q = next(it).rstrip('*'); L = len(q)
            if not L: continue
            c = collections.Counter(q); gr = sum(KD.get(x, 0) * k for x, k in c.items()) / L
            b = 0 if L < 100 else 1 if L < 200 else 2
            a[b] += 1
            if gr <= -1:
                a[6 + b] += 1
                if c['G'] / L >= 0.06: a[3 + b] += 1
        out.append((g, st, *a))
    assert next(it, None) is None, fn
    return out
if __name__ == '__main__':
    d, o = sys.argv[1], sys.argv[2]; n = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    files = sorted(glob.glob(os.path.join(d, '*.faa.gz')))
    acc = collections.defaultdict(lambda: [0] * 9); meta = {}
    with mp.Pool(n) as p:
        for i, res in enumerate(p.imap_unordered(one, files, chunksize=4)):
            for g, st, *a in res:
                meta[g] = st
                for k in range(9): acc[g][k] += a[k]
            if i % 100 == 0: print(i, len(files), flush=True)
    with open(o, 'w') as f:
        f.write('genome\tset\tn_lt100\tn_100_199\tn_ge200\th_lt100\th_100_199\th_ge200\tg_lt100\tg_100_199\tg_ge200\n')
        for g, a in acc.items(): f.write(g + '\t' + meta[g] + '\t' + '\t'.join(map(str, a)) + '\n')
    print('DONE genomes', len(acc))
