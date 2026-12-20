#!/usr/bin/env python3
"""Repeat frozen family/lineage validation, weighting the corrected target cohort."""
import argparse

import numpy as np
import pandas as pd

from reconcile import MISSING_COG, OUT, PROJECT, RESULTS, ROOT, RULES, annotation, read

TARGET_PRECISION = {"permissive": .60, "strict": .75}
WEIGHT_GRID = [.5, .75, 1, 1.25, 1.5, 2, 2.5, 3, 4]
SHARE_GRID = [.5, .6, .7, .8, .9, 1]
TARGET_DEFINITIONS = {
    "legacy": "legacy_unassigned",
    "methods": "methods_unassigned",
    "release_consensus": "release_consensus_unassigned",
    "release_no_informative_member": "release_unassigned",
}


def eligible(edges):
    return edges[edges.n_genera.ge(5) & edges.n_genera_adjacent.ge(3)]


def calls(edges, annot, category):
    edges = edges[["og", "n_genera", "partner", "n_genera_adjacent"]].copy()
    edges["w"] = edges.n_genera_adjacent / edges.n_genera
    edges["pcat"] = edges.partner.map(category)
    edges = edges.dropna(subset="pcat")
    votes = edges.groupby(["og", "pcat"]).w.sum().reset_index()
    votes["share"] = votes.w / votes.groupby("og").w.transform("sum")
    best = votes.sort_values("w", ascending=False).drop_duplicates("og").set_index("og").rename(columns={"w": "f"})
    best["true"] = category.reindex(best.index)
    best = best.join(annot[["sequence_dark", "single", "legacy_unassigned", "methods_unassigned",
                            "release_consensus_unassigned", "release_unassigned"]])
    for column in TARGET_DEFINITIONS.values():
        assert not best[column].isna().any(), (column, int(best[column].isna().sum()))
    return best


def test_families(frame):
    result = frame[~frame.sequence_dark & frame.single & frame.true.notna()].copy()
    result["ok"] = result.pcat.eq(result.true)
    return result


def group_by_neighbour(known, edges):
    parents = {family: family for family in known.index}

    def find(family):
        while parents[family] != family:
            parents[family] = parents[parents[family]]
            family = parents[family]
        return family

    top = edges.sort_values("n_genera_adjacent", ascending=False).drop_duplicates("og")
    for focal, neighbour in zip(top.og, top.partner):
        if focal in parents and neighbour in parents:
            parents[find(focal)] = find(neighbour)
    return pd.Series({family: find(family) for family in known.index})


def within_rule(c, weight, share):
    return c[c.f.ge(weight) & c.share.ge(share)]


def train_rule(known, min_precision):
    best = None
    most_calls = 49
    for weight in WEIGHT_GRID:
        for share in SHARE_GRID:
            included = within_rule(known, weight, share)
            if len(included) > most_calls and included.ok.mean() >= min_precision:
                best = (weight, share)
                most_calls = len(included)
    assert best is not None
    return best


def evaluate(scheme, split, train, test, targets, rows, per_category):
    for rule, fixed in RULES.items():
        selected = train_rule(train, TARGET_PRECISION[rule])
        for kind, (weight, share) in (("chosen", selected), ("published", fixed)):
            x = within_rule(test, weight, share)
            train_used = within_rule(train, weight, share)
            u = within_rule(targets, weight, share)
            rows.append(dict(scheme=scheme, split=split, rule=rule, thresholds=kind, f=weight, share=share,
                             train_n=len(train_used), train_precision=train_used.ok.mean(), test_n=len(x),
                             test_precision=x.ok.mean(), most_frequent=x.true.value_counts(normalize=True).max(),
                             **{f"{name}_calls": int(u[column].sum()) for name, column in TARGET_DEFINITIONS.items()}))
            p = x.groupby("pcat").ok.agg(called="size", correct="sum")
            for name, column in TARGET_DEFINITIONS.items():
                p[f"{name}_calls"] = u[u[column]].pcat.value_counts()
            per_category.append(p.fillna(0).assign(scheme=scheme, rule=rule, thresholds=kind))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full-edges", default=ROOT / "sorting_draft/inputs/og_neighbours.tsv.gz")
    parser.add_argument("--lineage-edges", default=PROJECT / "nb.neighbours.tsv.gz")
    args = parser.parse_args()
    a = read(OUT / "reconciled_families.tsv.gz", index_col="og", keep_default_na=False)
    original = annotation(ROOT / "sorting_draft/inputs/og_annot.tsv.gz")
    category = original.cog.str[0].where(~original.cog.isin(MISSING_COG))
    a["single"] = a.cog.str.len().eq(1)
    a["legacy_unassigned"] = ~a.sequence_dark & a.cog.isin(MISSING_COG)

    edges = eligible(read(args.full_edges))
    whole = calls(edges, a, category)
    known = test_families(whole)
    group = group_by_neighbour(known, edges)
    group_size = group.value_counts()
    print(f"Known single-COG test families {len(known)} across {len(group_size)} groups", flush=True)
    del edges
    rng = np.random.default_rng(23)
    rows, categories = [], []
    for split in range(20):
        assignment = pd.Series(rng.integers(0, 2, len(group_size)), index=group_size.index.to_numpy())
        side = group.map(assignment)
        for part in (0, 1):
            evaluate("family", split, known[side == part], known[side != part], whole, rows, categories)

    lineage_edges = eligible(read(args.lineage_edges))
    by_lineage = {part: calls(lineage_edges[lineage_edges.group.eq(part)], a, category) for part in ("A", "B")}
    del lineage_edges
    known_lineage = {part: test_families(c) for part, c in by_lineage.items()}
    for train, test in (("A", "B"), ("B", "A")):
        evaluate("lineage", f"{train}->{test}", known_lineage[train], known_lineage[test], by_lineage[test], rows, categories)
    for split in range(20):
        assignment = pd.Series(rng.integers(0, 2, len(group_size)), index=group_size.index.to_numpy())
        for train, test in (("A", "B"), ("B", "A")):
            train_known, test_known = known_lineage[train], known_lineage[test]
            train_side = group.reindex(train_known.index).map(assignment)
            test_side = group.reindex(test_known.index).map(assignment)
            evaluate("lineage_and_family", f"{split}:{train}->{test}", train_known[train_side.eq(0)],
                     test_known[test_side.eq(1)], by_lineage[test], rows, categories)

    splits = pd.DataFrame(rows)
    splits.to_csv(OUT / "heldout_splits.tsv", sep="\t", index=False, float_format="%.8g")
    grouped = ["scheme", "rule", "thresholds"]
    p = pd.concat(categories).reset_index().groupby(grouped + ["pcat"]).sum().reset_index()
    p["precision"] = p.correct / p.called
    p.to_csv(OUT / "heldout_categories.tsv", sep="\t", index=False, float_format="%.8g")
    summary = []
    for (scheme, rule, thresholds), cat in p.groupby(grouped):
        evaluated = splits[splits.scheme.eq(scheme) & splits.rule.eq(rule) & splits.thresholds.eq(thresholds)]
        all_calls = within_rule(whole, *RULES[rule])
        for definition, column in TARGET_DEFINITIONS.items():
            pooled_w = cat[f"{definition}_calls"]
            app_w = cat.pcat.map(all_calls[all_calls[column]].pcat.value_counts()).fillna(0)
            supported = cat.called.ge(20)
            support_hits = pooled_w[supported].sum()
            app_support_hits = app_w[supported].sum()
            summary.append(dict(
                scheme=scheme, rule=rule, thresholds=thresholds, definition=definition,
                median_test_n=evaluated.test_n.median(), unweighted_precision=evaluated.test_precision.mean(),
                split_precision_min=evaluated.test_precision.min(), split_precision_max=evaluated.test_precision.max(),
                most_frequent_precision=evaluated.most_frequent.mean(),
                pooled_split_weighted_precision=(pooled_w[supported] * cat.precision[supported]).sum() / support_hits,
                pooled_split_target_coverage=support_hits / evaluated[f"{definition}_calls"].sum(),
                full_application_weighted_precision=(app_w[supported] * cat.precision[supported]).sum() / app_support_hits,
                full_application_covered=int(app_support_hits), full_application_total=int(all_calls[column].sum()),
            ))
    s = pd.DataFrame(summary)
    s.to_csv(OUT / "heldout_calibration.tsv", sep="\t", index=False, float_format="%.8g")
    print(s[s.scheme.eq("lineage_and_family")].to_string(index=False))


if __name__ == "__main__":
    main()
