#!/usr/bin/env python3
"""Member proteins of the sequence-dark families that occur in at least five species, for a member-level database
search. Usage: dark_members.py og_by_species.tsv.gz orthogroups_cluster.tsv orthogroups_all_seqs.fasta OUT_PREFIX"""
import sys, gzip
ogs, clu, fa, out = sys.argv[1:5]
dark = {}
for l in gzip.open(ogs, 'rt'):
    og, d, sps = l.rstrip('\n').split('\t')
    if d in ('1', 'True'): dark[og] = sps.count(',') + 1
keep = {og for og, n in dark.items() if n >= 5}; print('dark families', len(dark), 'in >=5 species', len(keep), flush=True)
mem = {}
for l in open(clu):
    r, m = l.rstrip('\n').split('\t')
    if r in keep: mem[m] = r
print('members', len(mem), flush=True)
with open(out + '.members.tsv', 'w') as fo:
    for m, r in mem.items(): fo.write(f'{m}\t{r}\t{dark[r]}\n')
w = False; n = 0
with open(out + '.faa', 'w') as fo:
    for l in open(fa):
        if l[0] == '>':
            w = l[1:].split()[0] in mem; n += w
        if w: fo.write(l)
print('sequences written', n)
