#!/usr/bin/env python3
"""Audit of the join between Pyrodigal gene predictions and the Bakta/eggNOG annotation (master gene tables).
For every gene: joined by exact coordinates (as in m1_master.py) or not; if not, why; and whether a join by
contig, strand and stop codon position (same reading frame end, different predicted start) recovers an annotation.
Per protein family (families in >= 5 species): member counts by join status and the majority annotation before
and after adding the stop-codon join.  Usage: audit_join.py SRC OUT NPROC OG_BY_SPECIES"""
import sys, os, gzip, glob, collections, multiprocessing as mp
SRC, OUT, NP, OGS = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
keep = set()
for l in gzip.open(OGS, 'rt'): keep.add(l.split('\t', 1)[0])
CATS = ['joined_egg', 'joined_noegg', 'stop_egg', 'stop_noegg', 'not_called', 'contig_unmapped', 'mag_not_in_bakta', 'no_bakta_file']
def inf(cog, ko): return (cog not in ('-', 'S', '')), (ko not in ('-', ''))
def one(fn):
    s = os.path.basename(fn)[:-7]
    egg = {}
    p = f'{SRC}/repann/{s}.emapper.tsv.gz'
    if os.path.exists(p):
        for l in gzip.open(p, 'rt'):
            f = l.rstrip('\n').split('\t')
            if len(f) < 21: continue
            egg[f[0]] = (f[4].split(',')[0].split('@')[0] if f[4] != '-' else '-', f[6], f[11].split(',')[0])
    bak = collections.defaultdict(lambda: collections.defaultdict(dict)); bstop = collections.defaultdict(lambda: collections.defaultdict(dict))
    p = f'{SRC}/repann/{s}.cds.tsv.gz'; hasbak = os.path.exists(p)
    if hasbak:
        for l in gzip.open(p, 'rt'):
            f = l.rstrip('\n').split('\t')
            bak[f[0]][f[1]][(f[2], f[3], f[4])] = f[5]
            bstop[f[0]][f[1]][(f[3] if f[4] == '+' else f[2], f[4])] = f[5]
    rows = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in gzip.open(fn, 'rt'):
        f = l.rstrip('\n').split('\t'); rows[f[0]][f[1]].append(f)
    cnt = collections.Counter(); nt = collections.Counter(); short = collections.Counter()
    fam = {}
    nb = sum(len(d) for m in bak.values() for d in m.values()); used = 0
    for mag, ctgs in rows.items():
        inv = collections.defaultdict(list)
        for bc, d in bak.get(mag, {}).items():
            for k in d: inv[k].append(bc)
        for ctg, genes in ctgs.items():
            c = collections.Counter(bc for g in genes for bc in inv.get((g[3], g[4], g[5]), ()))
            bc = c.most_common(1)[0][0] if c else None
            for f in genes:
                L = abs(int(f[4]) - int(f[3])) + 1
                if f[9] != '-':
                    e = egg.get(f'{mag}|{f[9]}'); cat = 'joined_egg' if e else 'joined_noegg'; used += 1
                elif not hasbak: cat = 'no_bakta_file'; e = None
                elif mag not in bak: cat = 'mag_not_in_bakta'; e = None
                elif bc is None: cat = 'contig_unmapped'; e = None
                else:
                    loc = bstop[mag][bc].get((f[4] if f[5] == '+' else f[3], f[5]))
                    if loc is None: cat = 'not_called'; e = None
                    else: e = egg.get(f'{mag}|{loc}'); cat = 'stop_egg' if e else 'stop_noegg'
                cnt[cat] += 1; nt[cat] += L; short[cat] += L < 300
                r = f[7]
                if r in keep:
                    a = fam.get(r)
                    if a is None: a = fam[r] = [collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()]
                    a[0][cat] += 1
                    if cat.startswith('joined'):
                        cg, ko = (e[1], e[2]) if e else ('-', '-'); a[1][cg] += 1; a[2][ko] += 1; a[3][cg] += 1; a[4][ko] += 1
                    elif cat.startswith('stop'):
                        cg, ko = (e[1], e[2]) if e else ('-', '-'); a[3][cg] += 1; a[4][ko] += 1
    return s, cnt, nt, short, nb, used, fam
if __name__ == '__main__':
    files = sorted(glob.glob(f'{SRC}/explore/master/*.tsv.gz'))
    os.makedirs(OUT, exist_ok=True)
    T = collections.Counter(); N = collections.Counter(); S = collections.Counter(); F = {}; NB = US = 0
    with mp.Pool(NP) as p, open(f'{OUT}/audit_by_sample.tsv', 'w') as fo:
        fo.write('sample\tbakta_cds\t' + '\t'.join(CATS) + '\n')
        for s, cnt, nt, short, nb, used, fam in p.imap_unordered(one, files, chunksize=1):
            T.update(cnt); N.update(nt); S.update(short); NB += nb; US += used
            fo.write(f'{s}\t{nb}\t' + '\t'.join(str(cnt[c]) for c in CATS) + '\n')
            for r, a in fam.items():
                b = F.get(r)
                if b is None: F[r] = a
                else:
                    for x, y in zip(b, a): x.update(y)
    tot = sum(T.values())
    with open(f'{OUT}/audit_summary.txt', 'w') as fo:
        fo.write(f'samples {len(files)}  genes {tot}  bakta CDS in the representative genomes {NB}  bakta CDS matched exactly {US}\n')
        fo.write('category\tgenes\tshare\tmean_length_nt\tshare_shorter_300nt\n')
        for c in CATS:
            if T[c]: fo.write(f'{c}\t{T[c]}\t{T[c]/tot:.4f}\t{N[c]/T[c]:.0f}\t{S[c]/T[c]:.3f}\n')
    def top(c): return c.most_common(1)[0][0] if c else 'NA'
    with gzip.open(f'{OUT}/audit_by_family.tsv.gz', 'wt') as fo:
        fo.write('og\tn_genes\t' + '\t'.join(CATS) + '\ttop_cog_exact\ttop_ko_exact\tn_coginf_exact\tn_ko_exact\ttop_cog_stop\ttop_ko_stop\tn_coginf_stop\tn_ko_stop\n')
        for r, a in F.items():
            ci = sum(v for k, v in a[1].items() if k not in ('-', 'S', '')); ki = sum(v for k, v in a[2].items() if k not in ('-', ''))
            ci2 = sum(v for k, v in a[3].items() if k not in ('-', 'S', '')); ki2 = sum(v for k, v in a[4].items() if k not in ('-', ''))
            fo.write(f'{r}\t{sum(a[0].values())}\t' + '\t'.join(str(a[0][c]) for c in CATS) + f'\t{top(a[1])}\t{top(a[2])}\t{ci}\t{ki}\t{top(a[3])}\t{top(a[4])}\t{ci2}\t{ki2}\n')
    print(open(f'{OUT}/audit_summary.txt').read())
