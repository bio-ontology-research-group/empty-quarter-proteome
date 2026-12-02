#!/usr/bin/env python3
"""Member-level route from paper families to atlas EQ representatives.

The atlas EQ representatives are genes of the assembly-level protein catalogue, named
sample::sample_contig_gene. A paper family member is named bin::sample_contig_gene. A member is
translated to sample::sample_contig_gene (sample = gene id without its last two fields) and looked up
among the atlas EQ representative ids. For every match the two protein sequences are compared, so the
route is checked rather than assumed (the paper's genes were called on the genomes, the atlas genes on
the assemblies).

Command used (inside gspa_map.sbatch):
  python gspa_member_route.py orthogroups_cluster.tsv orthogroups_all_seqs.fasta eq_targets.faa member_route.tsv.gz
Output columns: paper_family, member, atlas_rep, same_sequence (1/0/NA), len_paper, len_atlas
No randomness.
"""
import gzip
import sys


def read_fasta(path, keep=None):
    seqs, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and buf and (keep is None or cur in keep):
                    seqs[cur] = "".join(buf)
                cur, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if cur is not None and buf and (keep is None or cur in keep):
        seqs[cur] = "".join(buf)
    return seqs


def main():
    cluster, all_seqs, eq_faa, out = sys.argv[1:5]
    atlas = read_fasta(eq_faa)
    print(f"atlas EQ representatives: {len(atlas)}", flush=True)
    matches = []  # (family, member, atlas_rep)
    n_members = 0
    with open(cluster) as fh:
        for line in fh:
            rep, mem = line.rstrip("\n").split("\t")[:2]
            n_members += 1
            gene = mem.split("::", 1)[-1]
            key = gene.rsplit("_", 2)[0] + "::" + gene
            if key in atlas:
                matches.append((rep, mem, key))
    print(f"paper members: {n_members}; members that are atlas EQ representatives: {len(matches)}", flush=True)
    need = {m for _, m, _ in matches}
    paper = read_fasta(all_seqs, keep=need)
    n_same = 0
    with gzip.open(out, "wt") as fo:
        fo.write("paper_family\tmember\tatlas_rep\tsame_sequence\tlen_paper\tlen_atlas\n")
        for fam, mem, key in matches:
            a = atlas[key].rstrip("*")
            p = paper.get(mem)
            if p is None:
                same, lp = "NA", "NA"
            else:
                p = p.rstrip("*")
                same, lp = str(int(p == a)), str(len(p))
                n_same += p == a
            fo.write(f"{fam}\t{mem}\t{key}\t{same}\t{lp}\t{len(a)}\n")
    print(f"identical sequences: {n_same} of {len(matches)}", flush=True)


if __name__ == "__main__":
    main()
