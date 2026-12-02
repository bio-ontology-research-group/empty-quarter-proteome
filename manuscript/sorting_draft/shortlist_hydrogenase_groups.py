#!/usr/bin/env python3
"""Crosswalk of protein families to the hydrogenase groups and CoxL forms of the ecology paper.

The ecology paper typed every [NiFe]-hydrogenase large subunit (KEGG K06281) of the 5,438 species representatives by
its best DIAMOND hit in HydDB (groups 1h, 1l, 2a, ...), and every CoxL (K03520) by active-site motif (form I, form II,
unresolved). This script joins that gene-level typing to the protein families of the proteome paper through the
master gene tables (genome + Bakta locus tag), and counts which families lie near typed genes.

Inputs
  MASTER_DIR  one gzipped gene table per sample, no header: genome contig index start end strand gene family dark
              locus_tag product eggnog_og cog ko pfam desc
  TYPING      atmo_classification_v2.tsv of the ecology analysis (rep_id protein_id marker assignment pident qcov
              is_high_affinity); protein_id is the Bakta locus tag
  TAXONOMY    taxonomy_r232.tsv (genome ... canonical_gtdb_r232_classification as last column); a genome without a
              genus name is its own genus (as in og_neighbours)
  OUT_PREFIX
Outputs
  OUT_PREFIX_typed_genes.tsv.gz      every typed gene with its family (or 'unmatched')
  OUT_PREFIX_family_groups.tsv       per family: number of typed genes in each class, majority class and its share
  OUT_PREFIX_neighbour_groups.tsv.gz per (family, class, window): genera in which the family lies within W genes of a
                                     typed gene of that class on the same contig (W = 3 and 5), with the number of
                                     genera of the family overall
Classes: 1l, 1h, 2a, NiFe_other (other HydDB group 1/2 calls), coxL_formI, coxL_other (form II and unresolved).

Command used (Shaheen III, 2 Dec 2026):
  python3 shortlist_hydrogenase_groups.py $MASTER atmo_classification_v2.tsv taxonomy_r232.tsv hyd
No randomness.
"""
import sys, gzip, glob, collections

MD, TYP, TAX, OUT = sys.argv[1:5]


def cls_of(marker, assignment):
    if marker == 'hydB':
        g = assignment.replace('[NiFe]_Group_', '')
        return g if g in ('1l', '1h', '2a') else 'NiFe_other'
    if marker == 'coxL':
        return 'coxL_formI' if assignment.startswith('form_I|') else 'coxL_other'
    return None


typed = {}
for i, l in enumerate(open(TYP)):
    if i == 0:
        continue
    f = l.rstrip('\n').split('\t')
    c = cls_of(f[2], f[3])
    if c:
        typed[(f[0], f[1])] = c

genus = {}
for i, l in enumerate(open(TAX)):
    if i == 0:
        continue
    f = l.rstrip('\n').split('\t')
    t = f[-1].split(';')
    genus[f[0]] = t[5] if len(t) > 5 and t[5] != 'g__' else 'sp:' + f[0]

fam_gen = collections.defaultdict(set)
near = collections.defaultdict(set)            # (family, class, W) -> genera
fam_cls = collections.defaultdict(collections.Counter)
found = {}
for fn in sorted(glob.glob(MD + '/*.tsv.gz')):
    by = collections.defaultdict(list)
    for l in gzip.open(fn, 'rt'):
        f = l.rstrip('\n').split('\t')
        by[(f[0], f[1])].append(f)
    for (mag, ctg), gs in by.items():
        g = genus.get(mag, 'sp:' + mag)
        gs.sort(key=lambda x: int(x[2]))
        for x in gs:
            fam_gen[x[7]].add(g)
        for i, x in enumerate(gs):
            c = typed.get((mag, x[9]))
            if c is None:
                continue
            found[(mag, x[9])] = (x[7], x[6])
            fam_cls[x[7]][c] += 1
            for W in (3, 5):
                for j in range(max(0, i - W), min(len(gs), i + W + 1)):
                    if j != i:
                        near[(gs[j][7], c, W)].add(g)

with gzip.open(OUT + '_typed_genes.tsv.gz', 'wt') as fo:
    fo.write('genome\tlocus_tag\tclass\tfamily\tgene\n')
    for (mag, lt), c in sorted(typed.items()):
        fam, gene = found.get((mag, lt), ('unmatched', '-'))
        fo.write(f'{mag}\t{lt}\t{c}\t{fam}\t{gene}\n')
CL = ['1l', '1h', '2a', 'NiFe_other', 'coxL_formI', 'coxL_other']
with open(OUT + '_family_groups.tsv', 'w') as fo:
    fo.write('family\tn_genera\t' + '\t'.join('n_' + c for c in CL) + '\tmajority\tmajority_share\n')
    for fam, cnt in sorted(fam_cls.items(), key=lambda kv: -sum(kv[1].values())):
        tot = sum(cnt.values()); m, k = cnt.most_common(1)[0]
        fo.write(f'{fam}\t{len(fam_gen[fam])}\t' + '\t'.join(str(cnt[c]) for c in CL) + f'\t{m}\t{k / tot:.3f}\n')
with gzip.open(OUT + '_neighbour_groups.tsv.gz', 'wt') as fo:
    fo.write('family\tclass\twindow\tn_genera_near\tn_genera\n')
    for (fam, c, W), gs in sorted(near.items()):
        fo.write(f'{fam}\t{c}\t{W}\t{len(gs)}\t{len(fam_gen[fam])}\n')
print('typed', len(typed), 'matched to a family', len(found))
