#!/usr/bin/env python3
"""Extract and audit existing Bakta annotation evidence without new annotation calls."""
import argparse
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FOCAL = "48PRr2__single_SemiBin_47_sub::48PRr2_947334_4"
GZIP = {"method": "gzip", "mtime": 0}
MISSING = {"", "-", "NA"}
UNKNOWN = re.compile(
    r"hypothetical|unknown|uncharacteri|unassigned|DUF\d+|UPF\d+|pseudogene",
    re.IGNORECASE,
)
GENERIC = re.compile(
    r"^(?:putative |predicted |conserved )*(?:protein|domain|domains|family protein|"
    r"membrane protein|integral membrane protein|transmembrane protein|lipoprotein|"
    r"membrane-associated protein|alpha helical protein|small protein|secreted protein|"
    r"cytoplasmic protein|coiled-coil protein|cell surface protein|repeat-containing protein)$",
    re.IGNORECASE,
)
ZIP_LABELS = {
    "zip zinc transporter", "zinc/iron permease", "zip family metal transporter", "zinc permease",
}


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", keep_default_na=False, **kwargs)


def write(frame, path):
    frame.to_csv(path, sep="\t", index=False, compression=GZIP if path.suffix == ".gz" else None)


def product_class(product):
    if product in MISSING:
        return "missing"
    if UNKNOWN.search(product) or GENERIC.fullmatch(product):
        return "generic_or_unknown"
    return "named_label"


def named_pfam(label):
    return any(part and part != "-" and not part.upper().startswith(("DUF", "UPF"))
               for part in (token.strip() for token in label.split(",")))


def extract(root, evidence):
    results = root / "sorting_draft/results"
    tags = read(root / "revision/annotations/marker_annotation_evidence.tsv", dtype=str)
    context_literature = root / "revision/context/shortlist_unassigned_literature.tsv"
    if not context_literature.is_file():
        context_literature = results / "shortlist/shortlist_unassigned_literature.tsv"
    literature = read(context_literature, dtype=str).rename(columns={"lit_class": "current_lit_class"})
    tags = tags.rename(columns={"lit_class": "archived_lit_class"})
    tags = tags.merge(literature[["family", "current_lit_class"]], on="family", how="left", validate="one_to_one")
    assert len(tags) == 176 and tags.stable.eq("True").sum() == 40
    source = read(root / "revision/annotations/reconciled_families.tsv.gz",
                  usecols=["og", "methods_unassigned", "release_unassigned", "release_consensus_unassigned",
                           "release_state", "sequence_dark", "cog", "ko", "pfam", "eggnog_first_clause", "mixed_description",
                           "members", "mapped_members", "exact", "same_stop", "overlap", "none",
                           "release_informative", "release_top_cog", "release_top_ko"]).rename(columns={"og": "family", "mixed_description": "archived_mixed_description"})
    calls = read(results / "neighbour_calls_by_family.tsv.gz").rename(columns={"og": "family", "cls": "neighbour_class"})
    calls = calls[calls.f.ge(1) & calls.share.ge(.7)]
    calls = calls.merge(source[["family", "release_unassigned"]], on="family", validate="one_to_one")
    calls = calls[calls.release_unassigned].drop(columns="release_unassigned")
    assert len(calls) == 6178

    ids = set(tags.family) | set(calls.family)
    families = source[source.family.isin(ids)].copy()
    tags = tags.rename(columns={"class": "habitat_class", "desc": "habitat_candidate_description"})
    families = families.merge(tags[["family", "habitat_class", "habitat_candidate_description",
                                   "stable", "named_pfam", "archived_lit_class", "current_lit_class",
                                   "pfam_tigrfam_2026", "literature", "context_pm2", "in_table2_function_group"]],
                              on="family", how="left", validate="one_to_one")
    families = families.merge(calls, on="family", how="left", validate="one_to_one")
    converg = read(root / "revision/convergence.tsv", low_memory=False)
    robust_km = set(converg.loc[converg.variable.eq("km") & converg.robust, "family"])
    assert len(robust_km) == 26
    families["in_176_habitat_markers"] = families.family.isin(tags.family)
    families["in_40_shortlist"] = families.family.isin(literature.family)
    families["in_6178_permissive_calls"] = families.family.isin(calls.family)
    families["in_772_strict_calls"] = families.f.ge(2) & families.share.ge(.9)
    families["joint_transect_marker"] = families.family.isin(robust_km)
    write(families.sort_values("family"), evidence / "families.tsv.gz")
    write(converg[converg.family.eq(FOCAL)], evidence / "focal_stability.tsv")
    write(converg[converg.family.isin(robust_km)], evidence / "joint_transect.tsv")
    profiles = read(results / "shortlist/shortlist_reps_domains.tsv.gz")
    write(profiles[profiles["query"].isin(literature.family)], evidence / "shortlist_profile_hits.tsv")

    loci = read(results / "shortlist/shortlist_loci_genes.tsv.gz", low_memory=False)
    full_locus = loci[loci.focal_family.eq(FOCAL)]
    write(full_locus, evidence / "focal_loci.tsv.gz")
    # Keep one original observation per actual gene ID, while recording its archive role.
    direct = loci.offset.eq(0) & loci.focal_family.eq(loci.family)
    cols = ["family", "gene", "genome", "contig", "index", "start", "end", "strand",
            "product", "eggnog_og", "cog", "ko", "pfam", "desc"]
    subset = loci[loci.family.isin(ids)][cols].copy()
    subset["focal_export"] = direct.reindex(subset.index)
    gene_identity = subset.drop(columns="focal_export").drop_duplicates()
    assert gene_identity.gene.is_unique
    subset = subset.sort_values("focal_export", ascending=False).drop_duplicates("gene")
    assert (subset[subset.focal_export].groupby("family").size().reindex(literature.family).fillna(0) > 0).all()
    taxonomy = read(root / "sorting_draft/inputs/taxonomy_r232.tsv")
    taxonomy = taxonomy.rename(columns={"canonical_gtdb_r232_classification": "taxonomy"})
    subset = subset.merge(taxonomy, on="genome", how="left", validate="many_to_one")
    assert subset.taxonomy.notna().all()
    write(subset.sort_values(["family", "gene"]), evidence / "member_products.tsv.gz")

    inputs = root / "sorting_draft/inputs"
    with gzip.open(inputs / "og_by_species.tsv.gz", "rt") as handle:
        carriers = next(set(row.rstrip("\n").split("\t")[2].split(","))
                        for row in handle if row.startswith(FOCAL + "\t"))
    assert carriers == set(subset.loc[subset.family.eq(FOCAL), "genome"])
    q = read(inputs / "q4_species_pref.tsv", usecols=["mag", "km_all", "km_all_nsite"]).rename(columns={"mag": "genome"})
    quality = read(inputs / "genome_traits.tsv", usecols=["mag", "completeness"]).rename(columns={"mag": "genome"})
    q = q.merge(quality, on="genome", how="left", validate="one_to_one")
    q = q.merge(taxonomy[["genome", "taxonomy"]], on="genome", how="left", validate="one_to_one")
    q["carrier"] = q.genome.isin(carriers)
    q["km_all"] = pd.to_numeric(q.km_all, errors="coerce")
    q["km_all_nsite"] = pd.to_numeric(q.km_all_nsite, errors="coerce")
    q["completeness"] = pd.to_numeric(q.completeness, errors="coerce")
    excluded = set((inputs / "excluded_genomes.txt").read_text().split())
    q["eligible"] = q.km_all_nsite.ge(10) & q.km_all.notna() & q.completeness.notna() & ~q.genome.isin(excluded)
    write(q, evidence / "focal_km_genomes.tsv.gz")

    available = [
        (results / "gspa/gspa_shortlist_stable_three_test.tsv", "family", "focal_atlas"),
        (results / "shortlist/shortlist_reps_domains.tsv.gz", "query", "focal_domain_hits"),
        (results / "shortlist/fitness_best_hits.tsv.gz", "q", "focal_fitness"),
        (results / "dark_class/dark_class_by_family.tsv.gz", "og", "focal_uniref"),
        (results / "effects/marker_effects.tsv", "family", "focal_effect"),
        (results / "sensitivity/revision_membership.tsv.gz", "family", "focal_sensitivity"),
        (results / "neighbour_calls_by_family.tsv.gz", "og", "focal_neighbour_vote"),
        (root / "revision/environment/results/qaidam_associations.tsv", "family", "focal_qaidam"),
        (root / "revision/benchmarks/pair_baseline_observed.tsv", "family", "focal_tip_pairs"),
        (root / "revision/environment/results/conductivity_matched_markers.tsv", "control_family", "focal_ec_control"),
        (root / "revision/environment/results/field_temperature_C_stable_marker_spatial_prediction.tsv", "family", "focal_temp_heldout"),
        (root / "revision/environment/results/pH_stable_marker_spatial_prediction.tsv", "family", "focal_ph_heldout"),
    ]
    for path, key, report in available:
        if path.is_file():
            frame = read(path, low_memory=False)
            write(frame[frame[key].eq(FOCAL)], evidence / f"{report}.tsv")


def families_audit(evidence, out):
    families = read(evidence / "families.tsv.gz", low_memory=False, na_values={"f": [""], "share": [""]})
    context_genes = read(evidence / "member_products.tsv.gz")
    master = evidence / "master_products.tsv.gz"
    has_master = master.is_file()
    if has_master:
        genes = read(master, low_memory=False)
        assert set(genes.family) == set(families.family)
        assert genes.gene.is_unique
        compare_columns = ["gene", "family", "product", "eggnog_og", "cog", "ko", "pfam"]
        observed = context_genes[compare_columns].merge(
            genes[compare_columns], on=compare_columns, how="inner", validate="one_to_one"
        )
        assert len(observed) == len(context_genes), "Cluster master genic annotations differ from the frozen context source"
        genes["focal_export"] = genes.gene.isin(context_genes.loc[context_genes.focal_export, "gene"])
        tax = read(evidence / "focal_km_genomes.tsv.gz", usecols=["genome", "taxonomy"])
        genes = genes.merge(tax, on="genome", validate="many_to_one", how="left")
        assert genes.taxonomy.notna().all()
    else:
        genes = context_genes
    genes["product_class"] = genes["product"].map(product_class)
    genes["has_named_pfam"] = genes.pfam.map(named_pfam)
    genes["name"] = genes.product_class.eq("named_label")
    genes["missing"] = genes.product_class.eq("missing")
    genes["generic"] = genes.product_class.eq("generic_or_unknown")
    genes["zip_label"] = genes["product"].str.lower().isin(ZIP_LABELS)
    a = genes.groupby("family").agg(observed_genes=("gene", "size"), observed_genomes=("genome", "nunique"),
                                    focal_export_genes=("focal_export", "sum"), observed_with_name=("name", "sum"),
                                    observed_missing=("missing", "sum"), observed_generic=("generic", "sum"),
                                    observed_with_named_pfam=("has_named_pfam", "sum"),
                                    observed_zip_label=("zip_label", "sum"))
    counts = genes.groupby(["family", "product", "product_class"]).size().rename("genes").reset_index()
    write(counts.sort_values(["family", "genes", "product"], ascending=[True, False, True]), out / "product_counts.tsv.gz")
    named = counts[counts.product_class.eq("named_label")]
    mode = named.sort_values(["genes", "product"], ascending=[False, True]).drop_duplicates("family").set_index("family")
    named_per_species = genes[genes["name"]].groupby("family").genome.nunique()
    a["observed_genomes_with_named_product"] = named_per_species
    a["most_frequent_named_member_product"] = mode["product"]
    a["most_frequent_named_member_count"] = mode["genes"]
    joined = families.merge(a, on="family", how="left", validate="one_to_one")
    for col in a.columns.drop("most_frequent_named_member_product"):
        joined[col] = joined[col].fillna(0).astype(int)
    joined["most_frequent_named_member_product"] = joined["most_frequent_named_member_product"].fillna("")
    reps = genes[genes.gene.eq(genes.family)][["family", "product"]].rename(columns={"product": "representative_bakta_product"})
    joined = joined.merge(reps, on="family", how="left", validate="one_to_one")
    joined["representative_bakta_product"] = joined.representative_bakta_product.fillna("")
    joined["archived_mixed_description_class"] = joined.archived_mixed_description.map(product_class)
    joined["has_named_mixed_description"] = joined.archived_mixed_description_class.eq("named_label")
    joined["named_bakta_representative"] = joined.representative_bakta_product.map(product_class).eq("named_label")
    domains = read(evidence / "shortlist_profile_hits.tsv")
    domains["accepted"] = domains.domain_evalue.le(1e-3)
    domain_counts = domains.groupby("query").accepted.agg(archived_profile_rows="size", accepted_profile_rows="sum")
    joined = joined.merge(domain_counts, left_on="family", right_index=True, how="left", validate="one_to_one")
    joined[["archived_profile_rows", "accepted_profile_rows"]] = joined[
        ["archived_profile_rows", "accepted_profile_rows"]
    ].fillna(0).astype(int)
    joined["has_named_legacy_pfam"] = joined.pfam.map(named_pfam)
    joined["member_source"] = "no gene rows in the context export"
    joined.loc[joined.observed_genes.gt(0), "member_source"] = "partial context export"
    joined.loc[joined.in_40_shortlist, "member_source"] = "focal-family context export"
    if has_master:
        joined["member_source"] = "full 473-file project master archive"
        joined["archive_minus_release_family_members"] = joined.observed_genes - joined.members
        write(joined.loc[joined.archive_minus_release_family_members.ne(0),
                         ["family", "observed_genes", "members", "archive_minus_release_family_members"]],
              out / "master_archive_count_disagreements.tsv")
    else:
        joined["archive_minus_release_family_members"] = pd.NA
    assert joined.loc[joined.in_40_shortlist, "focal_export_genes"].gt(0).all()
    assert joined.loc[joined.in_40_shortlist, "focal_export_genes"].eq(
        joined.loc[joined.in_40_shortlist, "members"]
    ).all()
    write(joined, out / "audited_families.tsv.gz")

    masks = {
        "three_test_COG_KO_unassigned": joined.in_176_habitat_markers,
        "three_test_release_supported": joined.in_176_habitat_markers & joined.release_unassigned,
        "shortlist_all": joined.in_40_shortlist,
        "shortlist_class_i": joined.in_40_shortlist & joined.current_lit_class.eq("i"),
        "shortlist_class_ii": joined.in_40_shortlist & joined.current_lit_class.eq("ii"),
        "shortlist_class_iii": joined.in_40_shortlist & joined.current_lit_class.eq("iii"),
        "release_supported_permissive_calls": joined.in_6178_permissive_calls,
        "release_supported_strict_calls": joined.in_772_strict_calls,
        "joint_transect_COG_KO_unassigned": joined.in_176_habitat_markers & joined.joint_transect_marker,
    }
    summary = []
    for cohort, mask in masks.items():
        subset = joined[mask]
        summary.append({"cohort": cohort, "families": len(subset),
                        "named_mixed_description": subset.has_named_mixed_description.sum(),
                        "generic_or_unknown_mixed_description": subset.archived_mixed_description_class.eq("generic_or_unknown").sum(),
                        "missing_mixed_description": subset.archived_mixed_description_class.eq("missing").sum(),
                        "named_Bakta_representative_observed": subset.named_bakta_representative.sum(),
                        "named_mixed_description_or_legacy_Pfam": (subset.has_named_mixed_description | subset.has_named_legacy_pfam).sum(),
                        "families_with_observed_gene_rows": subset.observed_genes.gt(0).sum(),
                        "families_with_any_named_observed_product": subset.observed_with_name.gt(0).sum(),
                        "families_with_named_observed_product_and_no_named_mixed_description": (
                            subset.observed_with_name.gt(0) & ~subset.has_named_mixed_description
                        ).sum(),
                        "families_with_named_product_in_at_least_two_genomes": subset.observed_genomes_with_named_product.ge(2).sum(),
                        "families_with_named_product_in_majority_of_annotated_genes": (
                            subset.observed_with_name.gt(.5 * (subset.observed_genes - subset.observed_missing))
                        ).sum(),
                        "observed_genes": subset.observed_genes.sum(),
                        "observed_genes_with_name": subset.observed_with_name.sum(),
                        "fully_observed_in_focal_export": subset.in_40_shortlist.sum(),
                        "complete_archive_available": has_master})
    write(pd.DataFrame(summary), out / "cohort_product_coverage.tsv")
    display = ["family", "archived_lit_class", "current_lit_class", "pfam_tigrfam_2026", "archived_profile_rows", "accepted_profile_rows",
               "archived_mixed_description", "representative_bakta_product",
               "release_unassigned", "members", "mapped_members", "observed_with_name",
               "observed_generic", "observed_missing", "observed_with_named_pfam",
               "most_frequent_named_member_product", "most_frequent_named_member_count", "joint_transect_marker"]
    write(joined.loc[joined.in_40_shortlist, display], out / "shortlist_product_coverage.tsv")
    return joined, genes


def focal_audit(families, genes, evidence, out):
    focal = genes[genes.family.eq(FOCAL)].copy()
    assert len(focal) == 504
    assert focal.focal_export.all()
    focal["nt"] = focal.end - focal.start + 1
    assert focal.nt.mod(3).eq(0).all()
    focal["phylum"] = focal.taxonomy.str.split(";").str[1].str.removeprefix("p__")
    focal["domain"] = focal.taxonomy.str.split(";").str[0].str.removeprefix("d__")
    levels = focal.groupby(["domain", "phylum"]).agg(
        genes=("gene", "size"), genomes=("genome", "nunique"), zip_label=("zip_label", "sum"),
        any_named_product=("name", "sum"), missing_product=("missing", "sum"),
    ).reset_index()
    write(levels, out / "focal_products_by_lineage.tsv")
    products = focal.groupby(["product", "eggnog_og", "cog", "ko", "pfam"]).size().rename("genes").reset_index()
    write(products.sort_values("genes", ascending=False), out / "focal_product_counts.tsv")
    loci = read(evidence / "focal_loci.tsv.gz")
    key = ["genome", "contig", "focal_index"]
    zero = loci[loci.offset.eq(0)][key + ["strand", "start", "end", "gene"]].rename(columns={
        "strand": "focal_strand", "gene": "focal_gene", "start": "focal_start", "end": "focal_end",
    })
    loci = loci.merge(zero, on=key, validate="many_to_one")
    loci["relative_offset"] = loci.offset.where(loci.focal_strand.eq("+"), -loci.offset)
    loci["same_strand"] = loci.strand.eq(loci.focal_strand)
    near = loci[loci.relative_offset.ne(0)].copy()
    immediate = near[near.relative_offset.abs().eq(1)]
    named = near[~near.pfam.isin(MISSING)]
    context = named.groupby(["relative_offset", "pfam", "same_strand"]).size().rename("genes").reset_index()
    write(context.sort_values(["relative_offset", "genes"], ascending=[True, False]), out / "focal_context_profiles.tsv")
    ribosomal_context = near[near.relative_offset.abs().le(3) & near.pfam.str.contains("Ribosomal")].focal_gene.nunique()
    near_mge = near[near.relative_offset.abs().le(5) & near["product"].str.contains(
        "transposase|integrase|recombinase|plasmid|phage|viral|conjug", case=False
    )].focal_gene.nunique()
    neighbor_families = near[near.relative_offset.abs().le(3) & ~near.family.eq(FOCAL)].groupby(
        "family"
    ).focal_gene.nunique().sort_values(ascending=False)
    profiles = read(evidence / "focal_domain_hits.tsv")
    first50 = loci[loci.relative_offset.eq(0) & ~loci["product"].isin(MISSING)].head(50)["product"]
    assert len(first50) == 50
    rep = focal[focal.gene.eq(FOCAL)].iloc[0]
    f = families[families.family.eq(FOCAL)].iloc[0]
    s = {
        "family": FOCAL,
        "genes": len(focal),
        "genomes": focal.genome.nunique(),
        "genomes_with_more_than_one_copy": int(focal.genome.value_counts().gt(1).sum()),
        "max_genes_per_genome": int(focal.genome.value_counts().max()),
        "phylum_count": focal.phylum.nunique(),
        "zip_labelled_genes": int(focal.zip_label.sum()),
        "zip_labelled_genomes": focal.loc[focal.zip_label, "genome"].nunique(),
        "phyla_with_zip_label": focal.loc[focal.zip_label, "phylum"].nunique(),
        "genes_arCOG10317": int(focal.eggnog_og.eq("arCOG10317").sum()),
        "product_observed_genes": int((~focal.missing).sum()),
        "genes_with_member_COG": int((~focal.cog.isin(MISSING)).sum()),
        "genes_with_member_KO": int((~focal.ko.isin(MISSING)).sum()),
        "genes_with_member_Pfam": int((~focal.pfam.isin(MISSING)).sum()),
        "release_exact_coordinate_matches": int(f.exact),
        "release_shared_stop_matches": int(f.same_stop),
        "release_overlap_only": int(f.overlap),
        "release_unmapped": int(f["none"]),
        "representative_product": rep["product"],
        "representative_coding_nt": int(rep.nt),
        "representative_gene_index": int(rep["index"]),
        "coding_nt_min": int(focal.nt.min()),
        "coding_nt_median": float(focal.nt.median()),
        "coding_nt_max": int(focal.nt.max()),
        "first_gene_calls": int(focal["index"].eq(1).sum()),
        "both_adjacent_positions": int(immediate.groupby("focal_gene").size().eq(2).sum()),
        "near_ribosomal_gene_within_3": ribosomal_context,
        "near_potential_mobile_product_within_5": near_mge,
        "largest_neighbor_family_within_3": neighbor_families.index[0],
        "largest_neighbor_family_occurrences": int(neighbor_families.iloc[0]),
        "archived_Pfam_or_TIGRFAM_rows": len(profiles),
        "rows_passing_independent_domain_evalue_threshold_0_001": int(profiles.domain_evalue.le(1e-3).sum()),
        "first_50_joined_member_products": first50.value_counts().to_dict(),
        "first_50_joined_member_zip_label_count": int(first50.str.lower().isin(ZIP_LABELS).sum()),
    }
    (out / "focal_summary.json").write_text(json.dumps(s, indent=2) + "\n")


def geography_audit(evidence, out):
    q = read(evidence / "focal_km_genomes.tsv.gz")
    q = q[q.eligible].copy()
    q["km_all"] = pd.to_numeric(q.km_all)
    ranks = q.taxonomy.str.split(";", expand=True)
    q["domain"] = ranks[0].str[3:]
    q["phylum"] = ranks[1].str[3:]
    # Use the same family-to-domain fallback and order qualifier as taxonomy_helpers.family_strata.
    names = ranks.loc[:, range(5)].apply(lambda col: col.str[3:])
    strata = pd.Series("", index=q.index)
    for i, initial in enumerate("dpcof"):
        value = names[i]
        eligible = value.notna() & ~value.isin(["", "NA"])
        label = initial + "__" + value
        if initial != "f":
            label += "|" + names[3]
        strata.loc[eligible] = label[eligible]
    assert strata.ne("").all()
    q["stratum"] = strata
    results = []
    rng = np.random.default_rng(20261216)
    masks = {
        "all_eligible": pd.Series(True, index=q.index),
        "bacteria_only": q.domain.eq("Bacteria"),
        "archaea_only": q.domain.eq("Archaea"),
        "without_Pseudomonadota": ~q.phylum.eq("Pseudomonadota"),
    }
    for label, mask in masks.items():
        data = q[mask]
        means = data.groupby(["stratum", "carrier"]).km_all.mean().unstack()
        effects = (means[True] - means[False]).dropna()
        intervals = np.median(effects.to_numpy()[rng.integers(len(effects), size=(10_000, len(effects)))], axis=1)
        low, high = np.quantile(intervals, [.025, .975])
        results.append(dict(cohort=label, eligible_genomes=len(data), carrier_genomes=int(data.carrier.sum()),
                            informative_strata=len(effects), median_km=effects.median(), ci_low_km=low,
                            ci_high_km=high, positive_strata=int(effects.gt(0).sum())))
    published = read(evidence / "focal_effect.tsv").iloc[0]
    assert results[0]["informative_strata"] == published.taxonomic_families
    assert abs(results[0]["median_km"] - published.median_difference) < .001
    write(pd.DataFrame(results), out / "focal_km_lineage_sensitivity.tsv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract-from", type=Path, help="populate portable evidence from this review checkout")
    parser.add_argument("--evidence", type=Path, default=HERE / "evidence")
    parser.add_argument("--output", type=Path, default=HERE / "results")
    args = parser.parse_args()
    args.evidence.mkdir(exist_ok=True, parents=True)
    args.output.mkdir(exist_ok=True, parents=True)
    if args.extract_from:
        extract(args.extract_from, args.evidence)
    data, genes = families_audit(args.evidence, args.output)
    focal_audit(data, genes, args.evidence, args.output)
    geography_audit(args.evidence, args.output)


if __name__ == "__main__":
    main()
