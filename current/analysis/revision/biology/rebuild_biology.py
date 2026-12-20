#!/usr/bin/env python3
"""Compare whole-cohort and same-batch habitat marker biology using frozen rules."""
import argparse
import collections
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
KEYS = ["RS", "RD", "DS", "km"]
DIRECTIONS = ["root-adjacent", "away from roots", "subsurface", "surface", "east", "west"]
TABLE_ORDER = ["root-adjacent", "away from roots", "east", "west", "subsurface", "surface"]
HABITAT = dict(zip(
    [("RS", "+"), ("RS", "-"), ("RD", "+"), ("RD", "-"), ("DS", "+"), ("DS", "-"), ("km", "+"), ("km", "-")],
    DIRECTIONS[:2] * 2 + DIRECTIONS[2:],
))
COG = {
    "V": "Defence", "T": "Signal transduction", "P": "Inorganic ion transport",
    "K": "Transcription", "Q": "Secondary metabolites", "I": "Lipid metabolism", "M": "Cell envelope",
    "C": "Energy production", "E": "Amino acid metabolism", "G": "Carbohydrate metabolism",
    "H": "Coenzyme metabolism", "J": "Translation", "N": "Cell motility", "L": "Replication and repair",
    "O": "Protein turnover", "U": "Intracellular trafficking", "F": "Nucleotide metabolism", "D": "Cell cycle",
    "A": "RNA processing", "B": "Chromatin structure", "W": "Extracellular structures",
    "Y": "Nuclear structure", "Z": "Cytoskeleton", "X": "Mobilome", "R": "General function prediction",
}
GZIP = {"method": "gzip", "mtime": 0}
METRICS = ["screen_t", "screen_q", "tree_t", "tree_q", "rp_t", "rp_q"]


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def write(frame, path):
    frame.to_csv(path, sep="\t", index=False, compression=GZIP if path.suffix == ".gz" else None)


def three_tests(frame):
    nonzero = frame.screen_t.ne(0)
    same_sign = np.sign(frame.screen_t).eq(np.sign(frame.tree_t)) & np.sign(frame.screen_t).eq(np.sign(frame.rp_t))
    return frame[["screen_q", "tree_q", "rp_q"]].lt(.05).all(axis=1) & nonzero & same_sign


def extract(review, batch, transect, evidence):
    results = review / "sorting_draft/results"
    base = read(results / "habitat_marker_candidates.tsv.gz")
    original = base[three_tests(base)].copy()
    assert original.groupby("variable").size().reindex(KEYS).tolist() == [207, 317, 81, 381]
    refits = []
    for key in KEYS:
        if key == "km":
            source = transect / "results/robust.tsv.gz"
            m = read(source).rename(columns={"robust_t": "rp_t", "robust_q": "rp_q"})
        else:
            source = batch / f"results/robust_full_{key}.tsv.gz"
            m = read(source).rename(columns={"t": "rp_t", "q": "rp_q"})
            assert m.contrast.eq(key).all()
        m["variable"] = key
        q = three_tests(m)
        assert q.eq(m.three_tests).all()
        refits.append(m.loc[q, ["family", "variable"] + METRICS])
    matched = pd.concat(refits, ignore_index=True)
    matched["direction"] = np.where(matched.screen_t.gt(0), "+", "-")
    assert matched.groupby("variable").size().reindex(KEYS).tolist() == [199, 206, 51, 115]
    assert matched[matched.variable.ne("km")].family.nunique() == 414
    assert matched[matched.variable.eq("km")].direction.value_counts().to_dict() == {"+": 81, "-": 34}

    cols = ["family", "cls", "cog", "ko", "pfam", "desc", "n_species", "class_release", "n_matched",
            "n_members_with_function"]
    annotations = read(results / "habitat_tests_by_family.tsv.gz", usecols=cols)
    annotations = annotations.rename(columns={"cls": "class", "n_species": "catalogue_species"})
    old = original[["family", "variable", "direction", "class", "cog", "pfam", "desc"]].merge(
        annotations, on="family", validate="many_to_one", suffixes=("_candidate", "")
    )
    for col in ("class", "cog", "pfam", "desc"):
        assert old[f"{col}_candidate"].fillna("-").eq(old[col].fillna("-")).all(), col
    original = original[["family", "variable", "direction", "site_support"] + METRICS].merge(
        annotations, on="family", validate="many_to_one"
    )
    matched = matched.merge(annotations, on="family", validate="many_to_one")
    assert len(matched) == 571 and len(original) == 986
    frames = pd.concat([original.assign(analysis="original"), matched.assign(analysis="same_batch")], ignore_index=True)
    assert not frames.duplicated(["analysis", "family", "variable"]).any()
    assert ((frames.direction.eq("+")) == frames.screen_t.gt(0)).all()
    write(frames, evidence / "marker_calls.tsv.gz")

    taxonomy = read(review / "sorting_draft/inputs/taxonomy_r232.tsv")
    carrier_input = review / "sorting_draft/inputs/og_by_species.tsv.gz"
    family_ids = set(frames.family)
    carrier_rows = []
    with gzip.open(carrier_input, "rt") as handle:
        for line in handle:
            key, _, members = line.rstrip("\n").split("\t", 2)
            if key in family_ids:
                carrier_rows.append((key, members))
    carriers = pd.DataFrame(carrier_rows, columns=["family", "catalogue_carrier_genomes"])
    assert set(carriers.family) == family_ids
    assert carriers.family.is_unique
    write(carriers, evidence / "family_carriers.tsv.gz")
    write(taxonomy[["genome", "canonical_gtdb_r232_classification"]], evidence / "taxonomy.tsv.gz")
    write(read(results / "marker_biology/marker_function_groups.tsv", keep_default_na=False), evidence / "reported_function_groups.tsv")
    write(read(results / "marker_biology/marker_taxa_family.tsv", keep_default_na=False), evidence / "reported_taxonomic_groups.tsv")
    types = read(results / "shortlist/hydrogenase_family_groups.tsv")
    write(types[types.family.isin(family_ids)], evidence / "hydrogenase_types.tsv")
    thin = read(results / "sensitivity/revision_membership.tsv.gz")
    thin = thin[thin.family.isin(original.family) & (
        thin.setting.str.startswith("thin_") | thin.setting.isin(["within_batch", "known_batch"])
    )]
    # The sensitivity table concerns original candidates and its returned_two flag already checks the original sign.
    write(thin, evidence / "original_visit_thinning.tsv.gz")


def prepare(evidence):
    x = read(evidence / "marker_calls.tsv.gz")
    x["habitat"] = [HABITAT[v, d] for v, d in zip(x.variable, x.direction)]
    assert three_tests(x).all()
    key = ["family", "variable", "direction"]
    orig = x[x.analysis.eq("original")]
    mat = x[x.analysis.eq("same_batch")]
    overlap = mat.merge(orig[key], on=key, validate="one_to_one")
    expected = overlap.groupby("variable").size().reindex(KEYS).tolist()
    assert expected == [60, 102, 8, 66], expected
    baseline_families = set(orig.family)
    baseline_vars = set(zip(orig.family, orig.variable))
    baseline_dirs = set(zip(orig.family, orig.habitat))
    baseline_keys = set(zip(*(orig[c] for c in key)))
    x["was_original_family"] = x.family.isin(baseline_families)
    x["was_original_contrast"] = [pair in baseline_vars for pair in zip(x.family, x.variable)]
    x["was_original_direction_group"] = [pair in baseline_dirs for pair in zip(x.family, x.habitat)]
    x["was_original_same_contrast_sign"] = [entry in baseline_keys for entry in zip(*(x[c] for c in key))]
    x["was_original_in_scope"] = x.family.isin(set(orig.loc[orig.variable.ne("km"), "family"])).where(
        x.variable.ne("km"), x.family.isin(set(orig.loc[orig.variable.eq("km"), "family"]))
    )
    return x


def term_hits(frame, regex):
    # Reproduce the original case-sensitive regex on Pfam names and description.
    pfam = frame.pfam.fillna("")
    text = frame.desc.fillna("")
    combined_match = (pfam + " | " + text).map(lambda value: bool(regex.search(value)))
    pfam_match = pfam.map(lambda value: bool(regex.search(value)))
    text_match = text.map(lambda value: bool(regex.search(value)))
    return combined_match, pfam_match, text_match


def function_counts(calls, groups, out):
    direction_rows = calls.drop_duplicates(["analysis", "family", "habitat"])
    call_counts = direction_rows.groupby(["analysis", "habitat"]).size()
    categories = []
    sources = []
    for row in groups[["function", "pattern"]].itertuples(index=False):
        if row.pattern:
            regex = re.compile(r"\bDUF421\b" if row.function=="DUF421" else row.pattern)
            matched, pfam, text = term_hits(direction_rows, regex)
            members = direction_rows[matched].assign(pfam_regex_match=pfam, description_regex_match=text)
        else:
            members = direction_rows.assign(pfam_regex_match=False, description_regex_match=False)
        sources.append(members.assign(function=row.function))
        for habitat in DIRECTIONS:
            a = members[members.habitat.eq(habitat)]
            old = a[a.analysis.eq("original")]
            new = a[a.analysis.eq("same_batch")]
            categories.append(dict(function=row.function, habitat=habitat, original=len(old), same_batch=len(new),
                                   original_denominator=int(call_counts.get(("original", habitat), 0)),
                                   same_batch_denominator=int(call_counts.get(("same_batch", habitat), 0)),
                                   reused_family_direction=int(new.was_original_direction_group.sum()),
                                   reused_exact_contrast_and_direction=new.family.isin(calls.loc[
                                       calls.analysis.eq("same_batch") & calls.habitat.eq(habitat)
                                       & calls.was_original_same_contrast_sign, "family"]).sum(),
                                   same_batch_new_family_direction=int((~new.was_original_direction_group).sum()),
                                   same_batch_globally_new=int((~new.was_original_family).sum())))
    counts = pd.DataFrame(categories)
    original = counts.pivot(index="function", columns="habitat", values="original")
    baseline = groups.set_index("function")[DIRECTIONS]
    baseline.loc["DUF421",["root-adjacent","east"]]=[0,4]
    assert original.loc[baseline.index, DIRECTIONS].equals(baseline), (original - baseline).stack()
    source = pd.concat(sources, ignore_index=True)
    write(counts, out / "table2_functions.tsv")
    write(source, out / "table2_function_source_rows.tsv.gz")
    return counts, source


def family_lineages(calls, evidence, out):
    ta = read(evidence / "taxonomy.tsv.gz")
    tx = {}
    for row in ta.itertuples(index=False):
        ranks = row.canonical_gtdb_r232_classification.split(";")
        if len(ranks) > 4 and len(ranks[4]) > 3:
            tx[row.genome] = ";".join(ranks[1:5])
    catalogue_counts = collections.Counter(tx.values())
    carriers = read(evidence / "family_carriers.tsv.gz")
    lineages = []
    for row in carriers.itertuples(index=False):
        counts = collections.Counter(tx[genome] for genome in row.catalogue_carrier_genomes.split(",") if genome in tx)
        if counts:
            top, n = counts.most_common(1)[0]
            lineages.append(dict(family=row.family, lineage=top, top_lineage_carriers=n,
                                 tied_main_lineages=sum(count == n for count in counts.values())))
    tx_map = pd.DataFrame(lineages)
    source = calls.merge(tx_map, on="family", how="left", validate="many_to_one")
    assert source.lineage.notna().all()
    write(source, out / "table2_taxa_source_rows.tsv.gz")

    top_source = source.drop_duplicates(["analysis", "family"])
    taxa = read(evidence / "reported_taxonomic_groups.tsv")
    old_rank = taxa.lineage.tolist()
    old_rank_order = {lineage: i for i, lineage in enumerate(old_rank)}
    totals = top_source.groupby(["analysis", "lineage"]).size().unstack(0, fill_value=0)
    totals["catalogue_genomes"] = totals.index.map(catalogue_counts)
    totals["old_rank"] = pd.Series(old_rank_order).reindex(totals.index)
    totals["old_rank"] = totals.old_rank.fillna(len(old_rank))
    totals = totals.reset_index()
    orig_top = taxa.head(10).lineage.tolist()
    new_top = totals.sort_values(["same_batch", "lineage"], ascending=[False, True]).head(10).lineage.tolist()
    expected = taxa.set_index("lineage").markers_main_carrier
    counted = totals.set_index("lineage").original.reindex(expected.index).fillna(0).astype(int)
    assert expected.equals(counted)
    table2 = []
    for row in totals.itertuples():
        record = dict(lineage=row.lineage, catalogue_genomes=row.catalogue_genomes, original_all=row.original,
                      same_batch_all=row.same_batch, original_top10=row.lineage in orig_top,
                      same_batch_top10=row.lineage in new_top)
        x = source[source.lineage.eq(row.lineage)]
        for label in ["original", "same_batch"]:
            y = x[x.analysis.eq(label)]
            for habitat in DIRECTIONS:
                cell = y[y.habitat.eq(habitat)]
                record[f"{label}_{habitat}"] = len(cell)  # legacy Table 2 top counts contrast rows, not direction-unique families
                record[f"{label}_{habitat}_unique"] = cell.family.nunique()
        table2.append(record)
    by_taxon = pd.DataFrame(table2).sort_values(["same_batch_all", "original_all", "lineage"], ascending=[False, False, True])
    check = by_taxon[by_taxon.original_top10].set_index("lineage")
    ref = taxa.set_index("lineage").loc[orig_top]
    for habitat, keys in zip(DIRECTIONS, [["RS+", "RD+"], ["RS-", "RD-"], ["DS+"], ["DS-"], ["km+"], ["km-"]]):
        assert check.loc[orig_top, f"original_{habitat}"].eq(ref[keys].sum(axis=1)).all()
    write(by_taxon, out / "table2_taxa.tsv")
    return by_taxon


def fig3d(calls, out):
    r = calls[calls.variable.isin(["RS", "RD"]) & calls["class"].eq("known function")].copy()
    r["cog"] = r.cog.fillna("")
    single = r[r.cog.str.len().eq(1) & ~r.cog.isin(["S", "-"])].copy()
    single["category"] = single.cog.map(COG)
    assert single.category.notna().all()
    write(single, out / "figure3d_source_rows.tsv")
    rows = []
    for cog, c in single.groupby("cog"):
        row = dict(cog=cog, category=COG[cog])
        for analysis in ["original", "same_batch"]:
            g = c[c.analysis.eq(analysis)]
            row[f"{analysis}_root"] = g.loc[g.habitat.eq("root-adjacent"), "family"].nunique()
            row[f"{analysis}_away"] = g.loc[g.habitat.eq("away from roots"), "family"].nunique()
            row[f"{analysis}_distinct"] = g.family.nunique()
            row[f"show_{analysis}"] = g.family.nunique() >= 5
        row["show_either"] = row["show_original"] or row["show_same_batch"]
        rows.append(row)
    result = pd.DataFrame(rows)
    result["matched_balance"] = (result.same_batch_root - result.same_batch_away) / (
        result.same_batch_root + result.same_batch_away
    ).clip(lower=1)
    result = result.sort_values(["matched_balance", "category"])
    write(result, out / "figure3d_counts.tsv")
    return result


def marker_coverage(calls, function_source, out):
    identified = function_source[function_source.function.ne("all markers")]
    by_id = identified.groupby(["analysis", "family", "habitat"]).function.agg(lambda names: "; ".join(sorted(set(names))))
    flagged = calls.merge(by_id.rename("table2_groups"), left_on=["analysis", "family", "habitat"],
                          right_index=True, how="left", validate="many_to_one")
    flagged["table2_groups"] = flagged.table2_groups.fillna("")
    flagged["has_group"] = flagged.table2_groups.ne("")
    write(flagged, out / "all_marker_calls.tsv.gz")
    new = flagged[flagged.analysis.eq("same_batch") & ~flagged.was_original_same_contrast_sign]
    write(new, out / "new_same_batch_calls.tsv")
    cols = ["family", "variable", "habitat", "class", "cog", "ko", "pfam", "desc", "table2_groups"]
    write(new[~new.was_original_family][cols], out / "globally_new_same_batch_calls.tsv")
    rows = []
    for name in KEYS + ["paired_union", "all_union"]:
        scope = flagged.variable.eq(name) if name in KEYS else (
            flagged.variable.ne("km") if name == "paired_union" else pd.Series(True, index=flagged.index)
        )
        a = flagged[scope & flagged.analysis.eq("original")]
        b = flagged[scope & flagged.analysis.eq("same_batch")]
        fresh = b[~b.was_original_same_contrast_sign]
        groups = {
            "original": a, "same_batch": b, "same_batch_reused_exact_contrast_sign": b[b.was_original_same_contrast_sign],
            "same_batch_new_contrast_sign": fresh, "same_batch_new_in_scope": b[~b.family.isin(a.family)],
            "same_batch_new_globally": b[~b.was_original_family],
            "same_batch_reversed_sign": b[b.was_original_contrast & ~b.was_original_same_contrast_sign],
        }
        for cohort, g in groups.items():
            k = g[["family", "class"]].drop_duplicates()
            rows.append(dict(scope=name, cohort=cohort, contrast_rows=len(g), unique_families=g.family.nunique(),
                             known_function_families=k["class"].eq("known function").sum(),
                             original_COG_KO_unassigned_families=k["class"].eq("match, no function").sum(),
                             sequence_dark_families=k["class"].eq("no database match").sum(),
                             class_missing_families=k["class"].isna().sum(),
                             families_with_any_table2_alias=g[g.has_group].family.nunique(),
                             families_with_any_pfam=g[g.pfam.fillna("-").ne("-")].family.nunique(),
                             families_with_any_description=g[g.desc.fillna("-").ne("-")].family.nunique()))
    write(pd.DataFrame(rows), out / "annotation_coverage.tsv")


def key_aliases(source, evidence, out):
    groups = ["Flagellum and motor", "Sigma-70 factors", "Catalases", "Glycoside hydrolases",
              "RND efflux pump components", "TonB-dependent receptors", "Siderophore ABC permeases (FecCD)",
              "ABC permeases of binding-protein-dependent uptake", "[NiFe]-hydrogenase subunit and maturation"]
    entries = source[source.function.isin(groups)].copy()
    entries["interpretation"] = ""
    broad_motor = entries.pfam.fillna("").str.contains("MotA_ExbB", regex=False)
    generic_flagellar_desc = entries.pfam.fillna("").eq("CbiA")
    motor_group = entries.function.eq("Flagellum and motor")
    entries.loc[motor_group & broad_motor, "interpretation"] = "shared MotA/TolQ/ExbB domain"
    entries.loc[motor_group & generic_flagellar_desc, "interpretation"] = "CbiA profile with flagellum-organisation description"
    entries.loc[motor_group & ~broad_motor & ~generic_flagellar_desc, "interpretation"] = "other flagellar sequence annotation"
    entries.loc[entries.function.eq("TonB-dependent receptors"), "interpretation"] = "receptor class; substrate not assigned here"
    entries.loc[entries.function.eq("Siderophore ABC permeases (FecCD)"), "interpretation"] = "FecCD-family permease; substrate not assigned here"
    write(entries, out / "key_alias_source_rows.tsv")
    thin = read(evidence / "original_visit_thinning.tsv.gz")
    all_pairs = read(evidence / "marker_calls.tsv.gz")
    rows = []
    for (group, habitat), x in entries[entries.analysis.eq("original")].groupby(["function", "habitat"]):
        keys = source[(source.function.eq(group)) & source.analysis.eq("original") & source.habitat.eq(habitat)]
        vars = [v for v in KEYS if (v, "+") in HABITAT and (HABITAT[v, "+"] == habitat or HABITAT[v, "-"] == habitat)]
        pair = thin[thin.family.isin(keys.family) & thin.variable.isin(vars)].copy()
        # Filter using the original function-group contrast rows, including both root contrasts.
        ok = all_pairs[all_pairs.analysis.eq("original") & all_pairs.family.isin(keys.family)]
        ok = ok[[HABITAT[v, d] == habitat for v, d in zip(ok.variable, ok.direction)]]
        pair = pair.merge(ok[["family", "variable"]], on=["family", "variable"], validate="many_to_one")
        retained = pair[pair.returned_two].groupby("setting").family.nunique()
        visit = retained.reindex([f"thin_{i}" for i in range(1, 26)], fill_value=0)
        rows.append(dict(function=group, habitat=habitat, original=x.family.nunique(),
                         thin_min=visit.min(), thin_median=visit.median(), thin_max=visit.max(),
                         within_batch_retained=int(retained.get("within_batch", 0)),
                         known_batch_retained=int(retained.get("known_batch", 0))))
    write(pd.DataFrame(rows), out / "original_key_group_sensitivity.tsv")

    hyd = read(evidence / "hydrogenase_types.tsv")
    h = source[source.function.eq("[NiFe]-hydrogenase subunit and maturation")]
    write(h.merge(hyd, on="family", how="left", validate="many_to_one"), out / "hydrogenase_alias_evidence.tsv")

    duf = source[source.function.eq("DUF421")].copy()
    duf["exact_DUF421_profile"] = duf.pfam.fillna("").str.split(",").map(lambda tags: "DUF421" in tags)
    duf["exact_DUF4212_profile"] = duf.pfam.fillna("").str.split(",").map(lambda tags: "DUF4212" in tags)
    write(duf, out / "duf421_alias_evidence.tsv")


def esc(value):
    return str(value).replace("_", r"\_").replace("&", r"\&").replace("%", r"\%")


def latex_rows(path, rows):
    path.write_text("\n".join(" & ".join(map(str, row)) + r" \\" for row in rows) + "\n")


def tex(functions, taxa, out):
    x = functions.set_index(["function", "habitat"])
    cells = []
    display_labels = {
        "Flagellum and motor": "Flagellar or shared motor annotations",
        "Siderophore ABC permeases (FecCD)": "FecCD-family ABC permeases",
        "DUF421": "DUF421",
    }
    for group in functions.function.drop_duplicates():
        label = "All markers" if group == "all markers" else display_labels.get(group, group)
        line = ["{" + esc(label) + "}"]
        for direction in TABLE_ORDER:
            q = x.loc[group, direction]
            line.append(f"{q.original}/{q.same_batch}")
        cells.append(line)
    latex_rows(out / "function_rows.tex", cells)
    rows = []
    for a in taxa[taxa.original_top10 | taxa.same_batch_top10].itertuples(index=False, name=None):
        d = dict(zip(taxa.columns, a))
        lineage = d["lineage"].split(";")
        cells = [esc(lineage[-1][3:]), esc(lineage[0][3:]), d["catalogue_genomes"],
                 f"{d['original_all']}/{d['same_batch_all']}"]
        cells.extend(f"{d['original_' + h]}/{d['same_batch_' + h]}" for h in TABLE_ORDER)
        rows.append(cells)
    latex_rows(out / "taxa_rows.tex", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract", action="store_true")
    parser.add_argument("--review", type=Path, default=HERE.parents[1])
    parser.add_argument("--batch", type=Path, default=HERE.parent / 'batch')
    parser.add_argument("--transect", type=Path, default=HERE.parent / 'transect')
    parser.add_argument("--evidence", type=Path, default=HERE / "evidence")
    parser.add_argument("--output", type=Path, default=HERE / "results")
    args = parser.parse_args()
    args.evidence.mkdir(exist_ok=True, parents=True)
    args.output.mkdir(exist_ok=True, parents=True)
    if args.extract:
        extract(args.review, args.batch, args.transect, args.evidence)
    data = prepare(args.evidence)
    patterns = read(args.evidence / "reported_function_groups.tsv", keep_default_na=False)
    functions, sources = function_counts(data, patterns, args.output)
    taxa = family_lineages(data, args.evidence, args.output)
    fig3d(data, args.output)
    marker_coverage(data, sources, args.output)
    key_aliases(sources, args.evidence, args.output)
    tex(functions, taxa, args.output)


if __name__ == "__main__":
    main()
