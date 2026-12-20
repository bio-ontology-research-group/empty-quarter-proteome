#!/usr/bin/env python3
"""Amino acid totals per genome from the protein shards (same input as hydrophilic_by_genome.py).
Usage: composition_by_genome.py <shard dir> <out.tsv> [nproc]. One row per genome: set, number of proteins,
and the count of each of the 20 amino acids summed over all proteins."""
import sys, gzip, glob, os, collections, multiprocessing as mp
AA = 'ACDEFGHIKLMNPQRSTVWY'
def seqs(fn):
    s = []
    for l in gzip.open(fn, 'rt'):
        if l[0] == '>':
            if s: yield ''.join(s)
            s = []
        else: s.append(l.strip())
    if s: yield ''.join(s)
def one(fn):
    plan = [l.rstrip('\n').split('\t') for l in open(fn.replace('.faa.gz', '.genomes.tsv'))][1:]
    it = seqs(fn); out = []
    for g, uni, st, n in plan:
        c = collections.Counter(); k = 0
        for _ in range(int(n)):
            q = next(it); c.update(q); k += 1
        out.append((g, st, k, [c[a] for a in AA]))
    assert next(it, None) is None, fn
    return out
if __name__ == '__main__':
    d, o = sys.argv[1], sys.argv[2]; n = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    files = sorted(glob.glob(os.path.join(d, '*.faa.gz')))
    acc = collections.defaultdict(lambda: [0] * 21); meta = {}
    with mp.Pool(n) as p:
        for i, res in enumerate(p.imap_unordered(one, files, chunksize=4)):
            for g, st, k, a in res:
                meta[g] = st; acc[g][0] += k
                for j in range(20): acc[g][j + 1] += a[j]
            if i % 100 == 0: print(i, len(files), flush=True)
    with open(o, 'w') as f:
        f.write('genome\tset\tn_proteins\t' + '\t'.join(AA) + '\n')
        for g, a in acc.items(): f.write(g + '\t' + meta[g] + '\t' + '\t'.join(map(str, a)) + '\n')
    print('DONE genomes', len(acc))
