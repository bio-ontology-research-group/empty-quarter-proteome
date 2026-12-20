#!/usr/bin/env python3
"""Copies per genome of selected KEGG orthologue families (KOfam profiles with their published score thresholds),
from the protein shards. Usage: trait_genes_by_genome.py <shard dir> <kofam profiles dir> <ko_list> <panel.tsv>
<out.tsv> [nproc]. Environment variable SETS (comma-separated) restricts the search to genome sets. panel.tsv: KO <tab> group <tab> name. A protein counts for a family when its full-sequence
score (score type 'full') or its best domain score (score type 'domain') reaches the family threshold."""
import sys, gzip, glob, os, collections, multiprocessing as mp
import pyhmmer
ABC = pyhmmer.easel.Alphabet.amino()
def seqs(fn):
    s = []
    for l in gzip.open(fn, 'rt'):
        if l[0] == '>':
            if s: yield ''.join(s)
            s = []
        else: s.append(l.strip())
    if s: yield ''.join(s)
def init(pdir, kol, panel):
    global HMMS, THR
    thr = {}
    for l in (gzip.open(kol, 'rt') if kol.endswith('.gz') else open(kol)):
        a = l.rstrip('\n').split('\t')
        if a[0] != 'knum' and a[1] != '-': thr[a[0]] = (float(a[1]), a[2])
    HMMS = []; THR = {}
    for l in open(panel):
        k = l.split('\t')[0]
        with pyhmmer.plan7.HMMFile(os.path.join(pdir, k + '.hmm')) as h: HMMS.append(h.read())
        THR[k] = thr[k]
def one(fn):
    plan = [l.rstrip('\n').split('\t') for l in open(fn.replace('.faa.gz', '.genomes.tsv'))][1:]
    owner = []
    for g, uni, st, n in plan: owner += [(g, st)] * int(n)
    block = pyhmmer.easel.DigitalSequenceBlock(ABC)
    keep = set(os.environ['SETS'].split(',')) if os.environ.get('SETS') else None
    for i, q in enumerate(seqs(fn)):
        if keep is not None and i < len(owner) and owner[i][1] not in keep: q = 'X'
        q = q.rstrip('*').replace('*', 'X')
        block.append(pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=q or 'X').digitize(ABC))
    assert len(block) == len(owner), fn
    cnt = collections.Counter()
    for g, st in set(owner):
        if keep is None or st in keep: cnt[(g, st, '_seen')] = 1
    for hits in pyhmmer.hmmsearch(HMMS, block, cpus=1, E=1e-3):
        k = hits.query.name.decode() if isinstance(hits.query.name, bytes) else hits.query.name
        t, typ = THR[k]
        for h in hits:
            sc = h.score if typ == 'full' else max(d.score for d in h.domains)
            if sc >= t:
                g, st = owner[int(h.name.decode() if isinstance(h.name, bytes) else h.name)]; cnt[(g, st, k)] += 1
    return cnt
if __name__ == '__main__':
    d, pdir, kol, panel, o = sys.argv[1:6]; n = int(sys.argv[6]) if len(sys.argv) > 6 else 4
    kos = [l.split('\t')[0] for l in open(panel)]
    files = sorted(glob.glob(os.path.join(d, '*.faa.gz')))
    if os.environ.get('LIMIT'): files = files[:int(os.environ['LIMIT'])]
    acc = collections.Counter()
    with mp.Pool(n, init, (pdir, kol, panel)) as p:
        for i, c in enumerate(p.imap_unordered(one, files, chunksize=2)):
            acc.update(c)
            if i % 50 == 0: print(i, len(files), flush=True)
    gs = sorted({(g, st) for g, st, k in acc})
    with open(o, 'w') as f:
        f.write('genome\tset\t' + '\t'.join(kos) + '\n')
        for g, st in gs: f.write(g + '\t' + st + '\t' + '\t'.join(str(acc[(g, st, k)]) for k in kos) + '\n')
    print('DONE genomes', len(gs))
