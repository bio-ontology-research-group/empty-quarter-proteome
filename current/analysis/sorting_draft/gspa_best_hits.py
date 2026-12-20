#!/usr/bin/env python3
"""Best atlas hit per query and universe under two mapping rules, from MMseqs2 convertalis output.

Input columns (convertalis --format-output):
  query,target,fident,alnlen,qlen,tlen,qstart,qend,tstart,tend,evalue,bits
Target ids carry the universe as prefix ("EQ|", "ATB|", "ADD|").
Rules (coverage = aligned span / length, for query and for target):
  primary: fident >= 0.5, query and target coverage >= 0.8 (the paper's own family definition)
  loose:   fident >= 0.3, query and target coverage >= 0.7
Per query and universe the hit with the highest bit score that passes the rule is kept.

Command used (inside gspa_map.sbatch):
  python gspa_best_hits.py hits.m8.gz best_hits.tsv.gz
No randomness.
"""
import gzip
import sys

RULES = {"primary": (0.5, 0.8), "loose": (0.3, 0.7)}


def main():
    src, out = sys.argv[1], sys.argv[2]
    best = {}  # (query, universe, rule) -> tuple
    op = gzip.open if src.endswith(".gz") else open
    with op(src, "rt") as fh:
        for line in fh:
            q, t, fid, alnlen, qlen, tlen, qs, qe, ts, te, ev, bits = line.rstrip("\n").split("\t")
            fid = float(fid); qlen = int(qlen); tlen = int(tlen)
            qcov = (int(qe) - int(qs) + 1) / qlen
            tcov = (int(te) - int(ts) + 1) / tlen
            bits = float(bits)
            uni, tid = t.split("|", 1)
            for rule, (mid, mcov) in RULES.items():
                if fid >= mid and qcov >= mcov and tcov >= mcov:
                    k = (q, uni, rule)
                    if k not in best or bits > best[k][4]:
                        best[k] = (tid, fid, qcov, tcov, bits, float(ev), qlen, tlen)
    with gzip.open(out, "wt") as fo:
        fo.write("query\tuniverse\trule\ttarget\tfident\tqcov\ttcov\tbits\tevalue\tqlen\ttlen\n")
        for (q, uni, rule), v in sorted(best.items()):
            tid, fid, qcov, tcov, bits, ev, qlen, tlen = v
            fo.write(f"{q}\t{uni}\t{rule}\t{tid}\t{fid:.3f}\t{qcov:.3f}\t{tcov:.3f}\t{bits:.1f}\t{ev:.2e}\t{qlen}\t{tlen}\n")
    print(f"best-hit rows: {len(best)}", flush=True)


if __name__ == "__main__":
    main()
