#!/usr/bin/env python3
"""Read only selected-family gene rows from an extracted master archive."""
import argparse
import csv
import gzip
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path

FIELDS = ["genome", "contig", "index", "start", "end", "strand", "gene", "family", "dark",
          "locus_tag", "product", "eggnog_og", "cog", "ko", "pfam", "desc"]


def selected_rows(path, families):
    result = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            record = line.rstrip("\n").split("\t")
            if len(record) != len(FIELDS):
                raise ValueError(f"{path}: expected {len(FIELDS)} fields, found {len(record)}")
            if record[7] in families:
                result.append(record)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("master", type=Path)
    parser.add_argument("families", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    with gzip.open(args.families, "rt") as handle:
        families = {r["family"] for r in csv.DictReader(handle, delimiter="\t")}
    sources = sorted(args.master.glob("*.tsv.gz"))
    assert len(sources) == 473, f"Expected 473 archived per-sample tables, got {len(sources)}"
    temp = args.output.with_name(f"{args.output.name}.partial")
    nrows = 0
    with gzip.open(temp, "wt", compresslevel=4) as output, ProcessPoolExecutor(max_workers=args.workers) as pool:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for rows in pool.map(selected_rows, sources, repeat(families), chunksize=4):
            writer.writerows(rows)
            nrows += len(rows)
    temp.replace(args.output)
    print(f"{len(sources)} member files, {len(families)} requested families, {nrows} matching genes")


if __name__ == "__main__":
    main()
