#!/usr/bin/env python
"""Per gene of the 237 archaeal genomes: export class (SignalP 6), unknown flag (no UniRef50 match) and the number of
protein-changing (N) and silent (S) sites (Nei-Gojobori counting, genetic code 11)."""
import sys, gzip, csv, itertools
W, R = sys.argv[1:3]
B = "TCAG"; AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
code = {a + b + c: AA[i] for i, (a, b, c) in enumerate(itertools.product(B, B, B))}
syn = {}
for cod, aa in code.items():
    s = 0.0
    for p in range(3):
        s += sum(code[cod[:p] + x + cod[p + 1:]] == aa for x in B if x != cod[p]) / 3.0
    syn[cod] = s
want = set(l.split("\t")[0] for l in open(f"{W}/code/thermo237.txt") if l.strip())
exp = {}; dark = {}
with gzip.open(f"{R}/signalp/harmonized_signalp6_predictions.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["genome_id"] in want: exp[r["gene_id"]] = (r["signalp_class"], r["sp_any"], r["cleavage_site_pos"])
with gzip.open(f"{R}/mmseqs/harmonized_uniref50_per_gene.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["genome_id"] in want: dark[r["gene_id"]] = (r["primary_direct_uniref50_dark"], r["direct_uniref50_max_pident"])
gid = {}
for r in csv.DictReader(open(f"{W}/ref/genes.tsv"), delimiter="\t"): gid[r["gene"]] = (r["gene_id"], r["genome"])
with open(f"{W}/ref/genes.fna") as f, open(f"{W}/results/p2/gene_classes.tsv", "w") as o:
    o.write("gene\tgenome\tlength\tS_sites\tN_sites\tpartial\tsp_class\texported\tcleavage\tdark\tmax_pident\n")
    for h in f:
        s = next(f).strip().upper(); g = h[1:].split()[0]; part = h.rsplit("partial=", 1)[1].strip()
        S = sum(syn.get(s[i:i + 3], 0.0) for i in range(0, len(s) - 2, 3)); n = sum(1 for i in range(0, len(s) - 2, 3) if s[i:i + 3] in syn) * 3
        G, gen = gid[g]; e = exp.get(G, ("NA", "NA", "NA")); d = dark.get(G, ("NA", "NA"))
        o.write(f"{g}\t{gen}\t{len(s)}\t{S:.2f}\t{n - S:.2f}\t{part}\t{e[0]}\t{e[1]}\t{e[2]}\t{d[0]}\t{d[1]}\n")
print("GENE_TABLE_DONE")
