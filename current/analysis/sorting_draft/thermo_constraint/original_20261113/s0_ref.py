#!/usr/bin/env python
"""Build reference (237 desert Thermoplasmatota), contig-to-genome table and prodigal-style gene file for inStrain."""
import gzip, sys, csv, os
W, MAGS, R = sys.argv[1:4]
PATHS = dict(l.rstrip("\n").split("\t") for l in open(f"{W}/code/thermo237.txt") if l.strip())
ids = list(PATHS)
comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
seqs = {}
with open(f"{W}/ref/ref.fa", "w") as o, open(f"{W}/ref/ref.stb", "w") as stb:
    for g in ids:
        name = None; buf = []
        def flush():
            if name:
                s = "".join(buf); seqs[name] = s; o.write(f">{name}\n{s}\n"); stb.write(f"{name}\t{g}\n")
        with open(PATHS[g]) as f:
            for line in f:
                if line.startswith(">"):
                    flush(); name = line[1:].split()[0]; buf = []
                else: buf.append(line.strip())
            flush()
n = 0; want = set(ids)
with gzip.open(f"{R}/genecall/harmonized_gene_manifest.tsv.gz", "rt") as f, open(f"{W}/ref/genes.fna", "w") as o, open(f"{W}/ref/genes.tsv", "w") as t:
    t.write("gene\tgene_id\tgenome\tcontig\tstart\tend\tstrand\n")
    for r in csv.DictReader(f, delimiter="\t"):
        if r["genome_id"] not in want: continue
        c = r["contig_id"]; s = seqs.get(c)
        if s is None: raise SystemExit("contig missing in reference: " + c)
        a, b = int(r["start"]), int(r["end"]); st = 1 if r["strand"] in ("1", "+", "+1") else -1
        sub = s[a - 1:b]
        if st == -1: sub = sub.translate(comp)[::-1]
        gid = f"{c}_{r['contig_gene_rank']}"
        o.write(f">{gid} # {a} # {b} # {st} # ID={n};partial={r['partial_flag']}\n{sub}\n")
        t.write(f"{gid}\t{r['gene_id']}\t{r['genome_id']}\t{c}\t{a}\t{b}\t{st}\n"); n += 1
print("REF_DONE genomes", len(ids), "contigs", len(seqs), "genes", n)
