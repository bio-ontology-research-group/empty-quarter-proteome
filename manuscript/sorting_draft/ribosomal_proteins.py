#!/usr/bin/env python3
"""Extract ribosomal proteins (control families of the trait panel) of every genome from protein shards, for
assigning a phylum by best hit to genomes with known taxonomy.
Usage: ribosomal_proteins.py <shard dir> <kofam profiles dir> <ko_list> <panel.tsv> <out.faa> [nproc]"""
import sys, glob, os, multiprocessing as mp
import pyhmmer
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trait_genes_by_genome as T
def init(pdir, kol, panel):
    import tempfile
    lines = [l for l in open(panel) if l.split('\t')[1] == 'Control']
    f = tempfile.NamedTemporaryFile('w', suffix='.tsv', delete=False, dir=os.environ.get('TMPDIR', '.')); f.writelines(lines); f.close()
    T.init(pdir, kol, f.name); os.unlink(f.name)
def one(fn):
    plan = [l.rstrip('\n').split('\t') for l in open(fn.replace('.faa.gz', '.genomes.tsv'))][1:]
    owner = []
    for g, uni, st, n in plan: owner += [g] * int(n)
    keep = set(os.environ['SETS'].split(',')) if os.environ.get('SETS') else None
    sets = {g: st for g, uni, st, n in plan}
    raw = []; block = pyhmmer.easel.DigitalSequenceBlock(T.ABC)
    for i, q in enumerate(T.seqs(fn)):
        q = q.rstrip('*').replace('*', 'X') or 'X'
        if keep is not None and sets[owner[i]] not in keep: q = 'X'
        raw.append(q); block.append(pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=q).digitize(T.ABC))
    out = []
    for hits in pyhmmer.hmmsearch(T.HMMS, block, cpus=1, E=1e-3):
        k = hits.query.name.decode() if isinstance(hits.query.name, bytes) else hits.query.name
        t, typ = T.THR[k]
        for h in hits:
            sc = h.score if typ == 'full' else max(d.score for d in h.domains)
            if sc >= t:
                i = int(h.name.decode() if isinstance(h.name, bytes) else h.name); out.append(f'>{owner[i]}|{k}|{i}\n{raw[i]}\n')
    return ''.join(out)
if __name__ == '__main__':
    d, pdir, kol, panel, o = sys.argv[1:6]; n = int(sys.argv[6]) if len(sys.argv) > 6 else 4
    files = sorted(glob.glob(os.path.join(d, '*.faa.gz')))
    with mp.Pool(n, init, (pdir, kol, panel)) as p, open(o, 'w') as f:
        for i, s in enumerate(p.imap_unordered(one, files, chunksize=2)):
            f.write(s)
            if i % 100 == 0: print(i, len(files), flush=True)
    print('DONE')
