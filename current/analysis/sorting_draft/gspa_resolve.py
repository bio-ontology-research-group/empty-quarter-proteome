#!/usr/bin/env python3
"""List the atlas representatives hit by the mapping and resolve EQ representatives to atlas family ids.

EQ representatives of the atlas input (4,292,446, the MAG-mapped UniRef50-dark representatives of the
assembly-level 90%/80% protein catalogue) became atlas families as follows (ga26_w4_stage2_calibrate_and_fuse.py):
a representative listed in eq_native_identity_crosswalk.tsv.gz with a family id starting with "E" takes that
id; otherwise its own id is the family id. ATB representatives are resolved to family ids later by joining
family_qc on rep_id; add5875 representatives are their own family ids.

Command used (inside gspa_analyse.sbatch):
  python gspa_resolve.py MAP_DIR OUT_DIR
Reads MAP_DIR/best_hits.tsv.gz, MAP_DIR/member_route.tsv.gz, MAP_DIR/tgt/in/ref_and_benchmarks/eq_native_identity_crosswalk.tsv.gz
Writes OUT_DIR/atlas_reps.tsv (universe, rep_id, fam_guess; fam_guess empty for ATB)
"""
import gzip
import sys
from pathlib import Path


def main():
    m, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    reps = set()
    with gzip.open(m / "best_hits.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t")
            reps.add((p[1], p[3]))
    with gzip.open(m / "member_route.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split("\t")
            reps.add(("EQ", p[2]))
    eq = {r for u, r in reps if u == "EQ"}
    xw = {}
    with gzip.open(m / "tgt/in/ref_and_benchmarks/eq_native_identity_crosswalk.tsv.gz", "rt") as fh:
        header = next(fh).rstrip("\n").split("\t")
        print("crosswalk header:", header, flush=True)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3 and p[2].startswith("E") and p[0] in eq:
                xw[p[0]] = p[2]
    with open(out / "atlas_reps.tsv", "w") as fo:
        fo.write("universe\trep_id\tfam_guess\n")
        for u, r in sorted(reps):
            fam = xw.get(r, r) if u == "EQ" else (r if u == "ADD" else "")
            fo.write(f"{u}\t{r}\t{fam}\n")
    print(f"atlas representatives hit: {len(reps)} (EQ {len(eq)}, of which {len(xw)} resolved through the crosswalk)", flush=True)


if __name__ == "__main__":
    main()
