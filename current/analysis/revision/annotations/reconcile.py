#!/usr/bin/env python3
"""Reconcile legacy annotations against release member-level counts."""
import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "sorting_draft/results"
OUT = Path(__file__).resolve().parent
PROJECT = ROOT / "revision/inputs"
MISSING_COG = {"-", "", "S"}
MISSING = {"-", ""}
RULES = {"permissive": (1, 0.7), "strict": (2, 0.9)}


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def annotation(path):
    frame = read(path, dtype=str, keep_default_na=False)
    assert list(frame.columns) == list("og dark n_genera eggnog_og cog ko pfam desc".split())
    # The producer's header is shifted. The first clause of the eggNOG description and the full eggNOG description with Bakta fallback have separate modes.
    frame.columns = "og dark n_genera cog ko pfam eggnog_first_clause mixed_description".split()
    assert frame.ko[~frame.ko.isin(MISSING)].str.startswith("ko:").mean() > 0.99
    frame = frame.set_index("og", verify_integrity=True)
    frame["n_genera"] = frame.n_genera.astype(int)
    frame["sequence_dark"] = frame.dark.eq("1")
    frame["methods_unassigned"] = (
        ~frame.sequence_dark & frame.cog.isin(MISSING_COG) & frame.ko.isin(MISSING)
    )
    frame["review_blank"] = frame[["cog", "ko", "pfam", "mixed_description"]].isin(MISSING).all(axis=1)
    frame["all_annotation_fields_blank"] = frame.review_blank & frame.eggnog_first_clause.isin(MISSING)
    return frame


def release_counts(path, families):
    columns = ["members", "exact", "same_stop", "overlap", "none", "genome_without_annotation",
               "release_with_cog", "release_with_ko", "release_informative",
               "exact_informative", "same_stop_informative"]
    totals = []
    cog_totals = []
    ko_totals = []
    for chunk in read(path, keep_default_na=False, dtype={"cog": str, "ko": str}, chunksize=500_000):
        chunk = chunk[chunk.og.isin(families)].copy()
        if chunk.empty:
            continue
        chunk["members"] = chunk.n
        for match in columns[1:6]:
            chunk[match] = chunk.n.where(chunk.cls.eq(match), 0)
        matched = chunk.cls.isin(["exact", "same_stop"])
        has_cog = ~chunk.cog.isin(MISSING_COG)
        has_ko = ~chunk.ko.isin(MISSING)
        informative = has_cog | has_ko
        chunk["release_with_cog"] = chunk.n.where(matched & has_cog, 0)
        chunk["release_with_ko"] = chunk.n.where(matched & has_ko, 0)
        chunk["release_informative"] = chunk.n.where(matched & informative, 0)
        chunk["exact_informative"] = chunk.n.where(chunk.cls.eq("exact") & informative, 0)
        chunk["same_stop_informative"] = chunk.n.where(chunk.cls.eq("same_stop") & informative, 0)
        totals.append(chunk.groupby("og", sort=False)[columns].sum())
        cog_totals.append(chunk[matched].groupby(["og", "cog"], sort=False).n.sum())
        ko_totals.append(chunk[matched].groupby(["og", "ko"], sort=False).n.sum())
    counts = pd.concat(totals).groupby(level=0, sort=False).sum()
    assert counts.members.eq(counts[columns[1:6]].sum(axis=1)).all()
    for key, parts in (("cog", cog_totals), ("ko", ko_totals)):
        tally = pd.concat(parts).groupby(level=[0, 1], sort=False).sum().reset_index()
        tally["max"] = tally.groupby("og", sort=False).n.transform("max")
        co_winners = tally[tally.n == tally["max"]]
        counts[f"release_top_{key}"] = co_winners.groupby("og", sort=False)[key].agg(
            lambda values: ";".join(sorted(values))
        )
        missing = MISSING_COG if key == "cog" else MISSING
        counts[f"release_top_{key}_missing"] = co_winners[key].isin(missing).groupby(co_winners.og).all()
    return counts


def reconcile(annot, crosswalk, audit):
    counts = release_counts(crosswalk, annot.index)
    frame = annot.join(counts, validate="one_to_one")
    count_cols = [name for name in counts if "_top_" not in name]
    frame[count_cols] = frame[count_cols].fillna(0).astype(int)
    frame["mapped_members"] = frame.exact + frame.same_stop
    frame["mapped_fraction"] = frame.mapped_members / frame.members.where(frame.members > 0)
    frame["release_state"] = "no crosswalk row"
    frame.loc[frame.members.gt(0), "release_state"] = "no exact or same-stop match"
    frame.loc[frame.mapped_members.gt(0), "release_state"] = "matched, no member COG or KO"
    frame.loc[frame.release_informative.gt(0), "release_state"] = "matched member with COG or KO"
    frame["release_unassigned"] = (
        frame.methods_unassigned & frame.mapped_members.gt(0) & frame.release_informative.eq(0)
    )
    frame["release_consensus_unassigned"] = (
        frame.methods_unassigned & frame.mapped_members.gt(0)
        & frame.release_top_cog_missing.eq(True) & frame.release_top_ko_missing.eq(True)
    )
    if audit:
        columns = ["og", "joined_egg", "joined_noegg", "stop_egg", "stop_noegg",
                   "n_coginf_exact", "n_ko_exact", "n_coginf_stop", "n_ko_stop"]
        join = read(audit, usecols=columns).set_index("og", verify_integrity=True)
        frame = frame.join(join, validate="one_to_one")
        frame["legacy_egg_members"] = frame.joined_egg + frame.stop_egg
    return frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annotation", type=Path, default=ROOT / "sorting_draft/inputs/og_annot.tsv.gz")
    parser.add_argument("--crosswalk", type=Path, default=PROJECT / "family_annotation_long.tsv.gz")
    parser.add_argument("--join-audit", type=Path, default=PROJECT / "audit_by_family.tsv.gz")
    args = parser.parse_args()
    a = reconcile(annotation(args.annotation), args.crosswalk, args.join_audit)
    calls = read(RESULTS / "neighbour_calls_by_family.tsv.gz").set_index("og", verify_integrity=True)
    hits = read(RESULTS / "shortlist/fitness_best_hits.tsv.gz").set_index("q", verify_integrity=True)
    compare = hits[["pcat", "f", "share", "cls"]].join(calls, lsuffix="_hit", validate="one_to_one")
    assert compare.pcat_hit.eq(compare.pcat).all()
    assert compare.cls_hit.eq(compare.cls).all()
    assert compare.f_hit.sub(compare.f).abs().max() < 1e-12
    assert compare.share_hit.sub(compare.share).abs().max() < 1e-12
    hit_map = calls.reindex(hits.index).join(a, validate="one_to_one")
    assert not hit_map.methods_unassigned.isna().any()
    hit_map.index.name = "q"
    columns = ["release_unassigned", "methods_unassigned", "pcat", "f", "share", "pfam",
               "cog", "ko", "review_blank", "release_state", "members", "mapped_members",
               "mapped_fraction", "release_informative", "release_top_cog", "release_top_ko"]
    hit_map[columns].to_csv(OUT / "fitness_annotation_map.tsv.gz", sep="\t", compression={"method": "gzip", "mtime": 0})
    # Retain exactly the families needed by the fixed and held-out call analyses and habitat comparisons.
    habitat = read(RESULTS / "habitat_tests_by_family.tsv.gz", usecols=["family"])
    subset = a.loc[a.index.isin(calls.index.union(habitat.family))]
    subset.to_csv(OUT / "reconciled_families.tsv.gz", sep="\t", compression={"method": "gzip", "mtime": 0})
    print(f"{len(hit_map):,} fitness hit families, {hit_map.release_unassigned.sum():,} release-supported COG/KO-unassigned")
    print(f"{len(a):,} source annotation families, {len(subset):,} with a retained call or habitat record")


if __name__ == "__main__":
    main()
