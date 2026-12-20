#!/usr/bin/env python3
"""Compare neighbour-call counts, categorical fitness and marker annotation evidence."""
import re

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from reconcile import MISSING, OUT, RESULTS, RULES, read

TARGET = ["orgId", "locusId"]
METABOLISM = set("CEFGHIPQ")
NUTRIENT = ("carbon source", "nitrogen source", "nutrient", "respiratory growth", "anaerobic")
UNKNOWN_DESCRIPTION = re.compile(
    r"^[- ]*$|unknown|uncharacteri|hypothetical|duf\d+|upf\d+|domain of unknown|unassigned|^protein$|^family$",
    re.IGNORECASE,
)


def anchor_markers():
    candidates = read(RESULTS / "habitat_marker_candidates.tsv.gz", keep_default_na=False,
                      na_values={"rp_q": [""], "rp_t": [""], "site_support": [""]})
    three = candidates.rp_q.lt(.05) & np.sign(candidates.rp_t).eq(np.sign(candidates.screen_t))
    stable = candidates[three].groupby("family").site_support.max().ge(.9)
    return candidates[three].drop_duplicates("family").set_index("family"), stable


def counts(a, calls, markers):
    legacy_hit = calls.cls.eq("match but no function")
    dark = calls.cls.eq("unknown (no database match)")
    m = read(RESULTS / "habitat_tests_by_family.tsv.gz", usecols=["family", "cls", "habitat_marker_any"]).set_index("family")
    rows = []
    for label, (weight, share) in RULES.items():
        rule = calls.f.ge(weight) & calls.share.ge(share)
        definitions = {
            "legacy": (legacy_hit, a.index.isin(m.index[m.cls.eq("match, no function")])),
            "methods": (a.methods_unassigned, a.methods_unassigned),
            "release_consensus": (a.release_consensus_unassigned, a.release_consensus_unassigned),
            "release_no_informative_member": (a.release_unassigned, a.release_unassigned),
        }
        for definition, (hit_mask, habitat_mask) in definitions.items():
            call_ids = calls.index[rule & pd.Series(hit_mask).reindex(calls.index, fill_value=False)]
            habitat_ids = a.index[habitat_mask]
            marker_ids = markers.index.intersection(habitat_ids)
            two_test_ids = m.index[m.habitat_marker_any].intersection(habitat_ids)
            rows.append(dict(rule=label, definition=definition, neighbour_families=len(call_ids),
                             neighbour_families_in_habitat_cohort=len(call_ids.intersection(m.index)),
                             sequence_dark_calls=int((rule & dark).sum()), marker_families=len(marker_ids),
                             both_neighbour_and_marker=len(call_ids.intersection(marker_ids)),
                             neighbour_or_marker=len(call_ids.union(marker_ids)),
                             two_test_families=len(two_test_ids),
                             both_neighbour_and_two_test=len(call_ids.intersection(two_test_ids)),
                             neighbour_or_two_test=len(call_ids.union(two_test_ids))))
    return pd.DataFrame(rows)


def matched_calibration(annot, calls):
    frame = calls.join(annot[["n_genera", "release_unassigned"]], validate="one_to_one")
    rows = []
    for rule, (weight, share) in RULES.items():
        subset = frame[frame.f.ge(weight) & frame.share.ge(share)].copy()
        subset["weight_bin"] = pd.cut(subset.f, [0, 1.5, 2, 3, 5, np.inf])
        subset["genus_bin"] = pd.cut(subset.n_genera, [0, 10, 20, 50, 100, np.inf])
        bins = ["weight_bin", "genus_bin"]
        known = subset[subset.cls.eq("known function")].assign(correct=lambda d: d.pcat.eq(d.true))
        target = subset[subset.release_unassigned]
        known_accuracy = known.groupby(bins, observed=True).correct.mean().rename("accuracy")
        target_size = target.groupby(bins, observed=True).size().rename("targets")
        joint = pd.concat([known_accuracy, target_size], axis=1).dropna()
        rows.append(dict(rule=rule, known_families=len(known), known_median_genera=known.n_genera.median(),
                         target_families=len(target), target_median_genera=target.n_genera.median(),
                         targets_in_covered_bins=int(joint.targets.sum()),
                         known_in_sample_accuracy=known.correct.mean(),
                         in_sample_accuracy_weighted_by_genera_and_call_weight=(
                             (joint.targets * joint.accuracy).sum() / joint.targets.sum()
                         )))
    return pd.DataFrame(rows)


def phenotype(groups):
    classes = {group.startswith(NUTRIENT) for group in groups.split(";")}
    if len(classes) > 1:
        return "mixed"
    return "nutrient" if True in classes else "other"


def metric(x, group_by_target):
    compared = x[x.phenotype.ne("mixed")]
    y = compared.phenotype.eq("nutrient")
    pred = compared.metabolism
    matrix = pd.crosstab(pred, y).reindex(index=[True, False], columns=[True, False], fill_value=0)
    agree = pred.eq(y)
    if len(agree):
        expected = pred.mean() * y.mean() + (1 - pred.mean()) * (1 - y.mean())
        odds_ratio, fisher_p = fisher_exact(matrix.to_numpy())
        rng = np.random.default_rng(20261203)
        sample = pd.DataFrame({"n": 1, "agree": agree}, index=compared.index)
        if group_by_target:
            sample = sample.groupby([compared.orgId, compared.locusId]).sum()
        draw = rng.integers(len(sample), size=(10_000, len(sample)))
        bootstrap = sample.agree.to_numpy()[draw].sum(axis=1) / sample.n.to_numpy()[draw].sum(axis=1)
        low, high = np.quantile(bootstrap, [.025, .975])
    else:
        expected = odds_ratio = fisher_p = low = high = np.nan
    return dict(with_phenotype=len(x), mixed=int(x.phenotype.eq("mixed").sum()),
                compared=len(compared), unique_targets=compared[TARGET].drop_duplicates().shape[0],
                agreed=int(agree.sum()), agreement=agree.mean(), independence=expected,
                metabolism_nutrient=matrix.loc[True, True], metabolism_other=matrix.loc[True, False],
                other_nutrient=matrix.loc[False, True], other_other=matrix.loc[False, False],
                odds_ratio=odds_ratio, fisher_p=fisher_p, bootstrap_lo=low, bootstrap_hi=high,
                median_identity=compared.pid.median())


def fitness(a):
    hits = read(RESULTS / "shortlist/fitness_best_hits.tsv.gz").set_index("q")
    annotations = [
        "cog", "ko", "pfam", "eggnog_first_clause", "mixed_description", "review_blank",
        "all_annotation_fields_blank", "methods_unassigned", "release_unassigned",
        "release_consensus_unassigned", "release_state", "members", "exact", "same_stop",
        "overlap", "none", "mapped_members", "mapped_fraction", "release_informative",
        "exact_informative", "same_stop_informative", "release_top_cog", "release_top_ko",
        "joined_egg", "joined_noegg", "stop_egg", "stop_noegg", "legacy_egg_members",
    ]
    b = hits[hits.cls.eq("match but no function") & hits.n_specific.gt(0)].join(a[annotations])
    assert b.groups.notna().all()
    b["phenotype"] = b.groups.map(phenotype)
    b["metabolism"] = b.pcat.isin(METABOLISM)
    b["expected_match"] = b.metabolism.eq(b.phenotype.eq("nutrient"))
    b["representative_first_gene"] = b.index.str.endswith("_1")
    b["target_coverage"] = b.len / b.slen
    rows = []
    for label, (weight, share) in RULES.items():
        x = b[b.f.ge(weight) & b.share.ge(share)]
        if label == "permissive":
            blank = x[x.review_blank & x.methods_unassigned & x.phenotype.ne("mixed")]
            blank.to_csv(OUT / "blank_fitness_audit.tsv", sep="\t")
        methods = x[x.methods_unassigned]
        release = x[x.release_unassigned]
        cohorts = {
            "legacy": x,
            "methods": methods,
            "methods_KO_present": x[~x.ko.isin(MISSING)],
            "methods_review_blank": methods[methods.review_blank],
            "methods_nonblank": methods[~methods.review_blank],
            "release_consensus": x[x.release_consensus_unassigned],
            "release_no_informative_member": release,
            "release_no_informative_nonblank": release[~release.review_blank],
            "release_supported_80pct_members": release[release.mapped_fraction.ge(.8)],
            "release_supported_legacy_egg": release[release.legacy_egg_members.gt(0)],
            "release_no_named_domain_or_product": release[
                ~release.pfam.map(is_named_pfam)
                & release.eggnog_first_clause.str.contains(UNKNOWN_DESCRIPTION)
                & release.mixed_description.str.contains(UNKNOWN_DESCRIPTION)
            ],
            "release_supported_50pct_identity": release[release.pid.ge(50)],
            "release_supported_70pct_target_coverage": release[release.target_coverage.ge(.7)],
            "release_informative_member": methods[methods.release_informative.gt(0)],
            "release_no_mapped_member": methods[methods.mapped_members.eq(0)],
        }
        for name, g in cohorts.items():
            # Highest bitscore, then identity and target coverage, then lexical family ID for a reproducible tie-break.
            ordered = g.sort_index().sort_values(["bits", "pid", "target_coverage"], ascending=False, kind="stable")
            representatives = ordered.drop_duplicates(TARGET)
            unanimous = g.groupby(TARGET).metabolism.transform("nunique").eq(1)
            for units, filtered in (("families", g), ("target_best_hit", representatives),
                                    ("target_unanimous_call", ordered[unanimous.reindex(ordered.index)].drop_duplicates(TARGET))):
                rows.append(dict(rule=label, cohort=name, units=units,
                                 **metric(filtered, group_by_target=units == "families")))
    return pd.DataFrame(rows)


def is_named_pfam(tag):
    return any(t and t != "-" and not t.upper().startswith(("DUF", "UPF"))
               for t in (part.strip() for part in str(tag).split(",")))


def marker_evidence(a, markers, stable):
    cohort = markers[markers["class"].eq("match, no function")].copy()
    a = a.rename(columns={"cog": "legacy_cog", "pfam": "legacy_pfam"})
    fields = ["legacy_cog", "legacy_pfam", "ko", "eggnog_first_clause", "mixed_description",
              "release_unassigned", "release_consensus_unassigned", "release_state",
              "members", "mapped_members", "release_informative", "release_top_cog", "release_top_ko"]
    cohort = cohort.join(a[fields])
    cohort["stable"] = stable
    cohort["named_pfam"] = cohort.pfam.map(is_named_pfam)
    cohort["specific_candidate_description"] = ~cohort.desc.str.contains(UNKNOWN_DESCRIPTION)
    cohort["specific_original_eggnog_first_clauseription"] = ~cohort.eggnog_first_clause.str.contains(UNKNOWN_DESCRIPTION)
    cohort["specific_mixed_description"] = ~cohort.mixed_description.str.contains(UNKNOWN_DESCRIPTION)
    cohort["named_pfam_or_specific_candidate_description"] = cohort.named_pfam | cohort.specific_candidate_description
    literature = read(OUT.parent / "context/shortlist_unassigned_literature.tsv", keep_default_na=False).set_index("family")
    cohort = cohort.join(literature[["pfam_tigrfam_2026", "lit_class", "literature", "context_pm2"]])
    assert cohort.stable.sum() == len(literature)
    function_groups = read(RESULTS / "marker_biology/marker_function_groups.tsv")
    function_groups = function_groups[function_groups.pattern.notna()]
    # Match the source Table 2 exactly, with one count per family and habitat direction.
    directions = {("RS", "+"): "root-adjacent", ("RD", "+"): "root-adjacent",
                  ("RS", "-"): "away from roots", ("RD", "-"): "away from roots",
                  ("DS", "+"): "subsurface", ("DS", "-"): "surface",
                  ("km", "+"): "east", ("km", "-"): "west"}
    all_rows = read(RESULTS / "habitat_marker_candidates.tsv.gz")
    all_rows = all_rows[all_rows.rp_q.lt(.05) & np.sign(all_rows.rp_t).eq(np.sign(all_rows.screen_t))].copy()
    all_rows["habitat"] = [directions[pair] for pair in zip(all_rows.variable, all_rows.direction)]
    all_rows = all_rows.drop_duplicates(["family", "habitat"])
    marker_text = all_rows.pfam.fillna("") + " | " + all_rows.desc.fillna("")
    rows = []
    overlap_ids = set()
    for function in function_groups.itertuples(index=False, name=None):
        label, *original_counts, pattern = function
        matched = all_rows[marker_text.map(lambda text: re.search(pattern, text) is not None)]
        touched = set(matched.family).intersection(cohort.index)
        overlap_ids.update(touched)
        row = dict(function=label, unique_marker_families=matched.family.nunique(),
                   unique_cog_ko_unassigned_families=len(touched),
                   unique_release_supported_unassigned_families=int(cohort.loc[sorted(touched), "release_unassigned"].sum()))
        for habitat, original_count in zip(function_groups.columns[1:-1], original_counts):
            ids = matched.loc[matched.habitat.eq(habitat), "family"]
            assert len(ids) == original_count, (label, habitat, len(ids), original_count)
            row[habitat] = len(ids)
            row[f"{habitat}, COG/KO-unassigned"] = int(ids.isin(touched).sum())
        rows.append(row)
    cohort["in_table2_function_group"] = cohort.index.isin(overlap_ids)
    pd.DataFrame(rows).to_csv(OUT / "table2_annotation_overlap.tsv", sep="\t", index=False)
    cohort = cohort.drop(columns=["variable", "direction", "screen_t", "screen_q", "genus_t", "tree_t",
                                  "tree_q", "site_support", "block_support", "rp_t", "rp_q"])
    cohort.to_csv(OUT / "marker_annotation_evidence.tsv", sep="\t")
    examples = read(RESULTS / "loci_figure_examples.tsv", keep_default_na=False)
    focal = examples[examples.position.eq(0)]
    focal.to_csv(OUT / "worked_example_annotations.tsv", sep="\t", index=False)
    return cohort


def main():
    a = read(OUT / "reconciled_families.tsv.gz", index_col="og", keep_default_na=False,
             na_values={"legacy_egg_members": [""]})
    calls = read(RESULTS / "neighbour_calls_by_family.tsv.gz").set_index("og")
    markers, stable = anchor_markers()
    count_table = counts(a, calls, markers)
    count_table.to_csv(OUT / "neighbour_counts.tsv", sep="\t", index=False)
    match = matched_calibration(a, calls)
    match.to_csv(OUT / "matched_calibration.tsv", sep="\t", index=False, float_format="%.8g")
    t = fitness(a)
    t.to_csv(OUT / "categorical_fitness.tsv", sep="\t", index=False, float_format="%.8g")
    cohort = marker_evidence(a, markers, stable)
    print(count_table.to_string(index=False))
    print(t[t.units.eq("target_best_hit")][["rule", "cohort", "compared", "agreed", "independence", "fisher_p"]].to_string(index=False))
    print(f"Marker annotation evidence for {len(cohort)} families, of which {cohort.stable.sum()} passed the site-support rule.")
    print(cohort[["named_pfam", "specific_candidate_description", "specific_original_eggnog_first_clauseription",
                  "specific_mixed_description", "named_pfam_or_specific_candidate_description"]].sum())
    print(cohort[cohort.stable].lit_class.value_counts())


if __name__ == "__main__":
    main()
