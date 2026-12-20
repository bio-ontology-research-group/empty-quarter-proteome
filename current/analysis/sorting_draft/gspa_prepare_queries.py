#!/usr/bin/env python3
"""Write the query FASTA for the mapping of the paper's protein families to the GSPA atlas.

Queries: the representative of every paper family present in at least MIN_SPECIES species genomes
(og_by_species.tsv.gz, third column = comma-separated species genomes), plus extra member ids
(Thermoplasmatota families and genes) given as id lists. Sequences are read from the MMSeqs2
`_all_seqs.fasta` file of the paper's clustering, in which a cluster header line (the representative
id) is directly followed by the member records; only headers followed by sequence lines are records.

Command used (inside gspa_map.sbatch):
  python gspa_prepare_queries.py OG_BY_SPECIES ALL_SEQS_FASTA OUT_DIR 5 EXTRA_LIST [EXTRA_LIST ...]
Outputs in OUT_DIR: queries.faa, query_sets.tsv (query id, set name), paper_families_nspecies.tsv.gz
No randomness.
"""
import gzip
import sys
from pathlib import Path


def main():
    og_by_species, all_seqs, out_dir, min_sp = sys.argv[1], sys.argv[2], Path(sys.argv[3]), int(sys.argv[4])
    extra = sys.argv[5:]
    out_dir.mkdir(parents=True, exist_ok=True)
    want = {}  # id -> set names
    with gzip.open(og_by_species, "rt") as fh, gzip.open(out_dir / "paper_families_nspecies.tsv.gz", "wt") as fo:
        fo.write("family\tn_species\n")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] in ("og", "family"):
                continue
            n = len(p[2].split(",")) if len(p) > 2 and p[2] else 0
            fo.write(f"{p[0]}\t{n}\n")
            if n >= min_sp:
                want.setdefault(p[0], set()).add(f"paper_ge{min_sp}")
    n_paper = len(want)
    for path in extra:
        name = Path(path).stem
        for line in open(path):
            if line.strip():
                want.setdefault(line.split("\t")[0].strip(), set()).add(name)
    print(f"paper families >= {min_sp} species: {n_paper}; total query ids: {len(want)}", flush=True)
    found = set()
    with open(all_seqs) as fh, open(out_dir / "queries.faa", "w") as fo:
        cur, buf = None, []
        def flush():
            if cur is not None and buf and cur in want and cur not in found:
                fo.write(f">{cur}\n{''.join(buf)}\n")
                found.add(cur)
        for line in fh:
            if line.startswith(">"):
                flush()
                cur, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
        flush()
    with open(out_dir / "query_sets.tsv", "w") as fo:
        fo.write("query\tset\tsequence_found\n")
        for q, sets in want.items():
            for s in sorted(sets):
                fo.write(f"{q}\t{s}\t{int(q in found)}\n")
    print(f"sequences written: {len(found)}; missing: {len(want) - len(found)}", flush=True)


if __name__ == "__main__":
    main()
