#!/usr/bin/env python3
"""Regenerate the shortlist and audit the paired and transect worked loci."""
import argparse
import importlib.util
import re
import sys
from pathlib import Path

import pandas as pd

OUT = Path(__file__).resolve().parent
REVIEW = OUT.parents[1]
YCI = "30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3"
CHRB_C = "T5Sr2__self_SemiBin_354::T5Sr2_657355_12"
CHRB_N = "F21PRr1__single_SemiBin_22_sub::F21PRr1_121798_4"
DUF4212 = "V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33"
DUF7990 = "V57PRr2__self_SemiBin_108::V57PRr2_115942_2"
ADH = "48PRr1__SemiBin_201::48PRr1_1365832_18"
ACTP_A = "48PRr2__self_SemiBin_603::48PRr2_602622_1"
ACTP_B = "38PRr3__single_SemiBin_71::38PRr3_720333_3"

LITERATURE = (
    "Liu, Pinto and Mascher 2018 doi:10.1128/JB.00437-18 describe conserved "
    "COG3795 DGPF/YciI–COG4941 ECF42 neighbourhoods and demonstrate ECF42-dependent "
    "regulation of DGPF homologues in Streptomyces venezuelae. Biochemical role remains unresolved."
)
KEY = ["focal_family", "genome", "contig", "focal_index"]
VARIABLE = {"RS": "R/S", "RD": "R/D", "DS": "D/S", "km": "Transect"}
DIRECTION = {"RS": {"+": "R", "-": "S"}, "RD": {"+": "R", "-": "D"},
             "DS": {"+": "D", "-": "S"}, "km": {"+": "east", "-": "west"}}


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def math_numbers(value):
    return re.sub(r"(?<![A-Za-z0-9])-(?=\d)", r"\\ensuremath{-}", str(value))


def write_rows(path, rows):
    path.write_text("\n".join(" & ".join(map(str, row)) + r" \\" for row in rows) + "\n")


def shortlist(path, result):
    literature = read(result / "shortlist/shortlist_unassigned_literature.tsv", keep_default_na=False).set_index("family")
    assert literature.at[YCI, "lit_class"] == "ii"
    literature.loc[YCI, ["lit_class", "literature"]] = ["i", LITERATURE]
    literature.at[YCI, "context_pm2"] = "+1 same-strand COG4941 ECF42-like sigma factor in 39/52 occurrences"
    studies = {
        "DUF305": "Orf91 copper-binding structure, Yang et al. 2022 doi:10.1016/j.jinorgbio.2022.111728",
        "DUF892": "YciF study, Singh et al. 2023 doi:10.1128/jb.00059-23",
        "DUF1330": "CmaL study, Worley et al. 2013 doi:10.1128/jb.01352-12"
    }
    for domain,reference in studies.items():
        hit = literature.pfam_tigrfam_2026.str.startswith(domain+" ")
        assert hit.sum()==(2 if domain=="DUF305" else 1)
        literature.loc[hit, ["lit_class", "literature"]] = ["i", reference]
    literature.loc[literature.lit_class=="ii","literature"]="Profile evidence only in the curated set"
    assert literature.lit_class.value_counts().to_dict() == {"ii": 17, "i": 16, "iii": 7}
    literature.to_csv(OUT / "shortlist_unassigned_literature.tsv", sep="\t")

    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("publication_helpers", path / "sorting_draft/publication_helpers.py")
    helpers = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helpers)
    s = read(result / "shortlist/shortlist_stable_three_test.tsv")
    rows = []
    member = read(OUT.parent / "annotations/reconciled_families.tsv.gz", usecols=["og", "release_unassigned"]).set_index("og").release_unassigned
    priority=read(OUT.parent/"habitat_tests_by_family.tsv.gz",index_col="family",usecols=["family","priority_RS","priority_RD","priority_km","priority_DS"])
    for r in s[s["class"].eq("match, no function")].itertuples():
        lit = literature.loc[r.family]
        domain = helpers.domain_names(lit.pfam_tigrfam_2026)
        domain = str(domain).replace("_", r"\_").replace("&", r"\&").replace("%", r"\%")
        domain = domain.replace("none (E<=1e-3)", r"unassigned ($E \le 10^{-3}$)")
        rows.append([f"{{{VARIABLE[r.variable]} ({DIRECTION[r.variable][r.direction]})}}",
                     *[math_numbers(f"{value:.1f}") for value in (r.screen_t, r.tree_t, r.rp_t)],
                     f"{100 * r.site_support:.0f}\\%", f"{r.species:,} ({r.phyla})", "Yes" if member.at[r.family] else "No", f"{domain} ({lit.lit_class})"+("*" if priority.at[r.family,"priority_"+r.variable] else "")])
    assert len(rows) == 44
    write_rows(OUT / "shortlist_rows.tex", rows)


def oriented(path, family_ids):
    loci = read(path, keep_default_na=False)
    loci = loci[loci.focal_family.isin(family_ids)]
    focals = loci[loci.offset.eq(0)][KEY + ["strand", "gene", "start", "end"]].rename(columns={
        "strand": "focal_strand", "gene": "focal_gene", "start": "focal_start", "end": "focal_end",
    })
    loci = loci.merge(focals, on=KEY, validate="many_to_one")
    loci["relative_offset"] = loci.offset.where(loci.focal_strand.eq("+"), -loci.offset)
    loci["same_strand"] = loci.strand.eq(loci.focal_strand)
    loci["coding_length_codons"] = (loci.end - loci.start + 1) // 3
    loci["gap_from_focal_bp"] = (loci.start - loci.focal_end - 1).where(
        loci.focal_strand.eq("+"), loci.focal_start - loci.end - 1,
    )
    return loci


def paired(result, conv, paired_effects):
    loci = oriented(result / "shortlist/shortlist_loci_genes.tsv.gz", [YCI, CHRB_C, CHRB_N])
    y = loci[loci.focal_family.eq(YCI)]
    yc = y[y.relative_offset.eq(0)]
    yn = y[y.relative_offset.eq(1) & y.same_strand & y.eggnog_og.eq("COG4941")]
    assert len(yc) == 52 and yc.eggnog_og.eq("COG3795").all()
    assert len(yn) == 39 and yn.pfam.eq("Sigma70_r2,Sigma70_r4_2").all()
    assert yn.family.nunique() == 2 and yn.family.value_counts().iloc[0] == 38
    assert (yn.gap_from_focal_bp.min(), yn.gap_from_focal_bp.max()) == (-25, 55)
    yn.to_csv(OUT / "ycii_sigma_occurrences.tsv", sep="\t", index=False)

    c = loci[loci.focal_family.eq(CHRB_C)]
    nc = c[c.relative_offset.eq(-1) & c.same_strand & c.eggnog_og.eq("COG4275")]
    cr = c[c.relative_offset.eq(1) & c.same_strand & c.eggnog_og.eq("COG2059") & c.pfam.eq("Chromate_transp")]
    assert (len(c[c.relative_offset.eq(0)]), len(nc), len(cr)) == (167, 149, 70)
    assert nc.family.eq(CHRB_N).sum() == 83
    assert len(nc[KEY].merge(cr[KEY], on=KEY, validate="one_to_one")) == 63
    texts = {
        YCI: r"DGPF/YciI, followed by ECF42-like sigma factor (39/52)",
        CHRB_C: r"ChrB C-terminal domain, preceded by ChrB-like (149/167), followed by ChrA-like (70/167)",
    }
    cohort = conv.set_index(["family", "variable"])
    effects = paired_effects[paired_effects.matched].set_index(["family", "variable"])
    rows = []
    output = []
    for f, var in [(YCI, "RS"), (CHRB_C, "RS"), (CHRB_C, "RD")]:
        effect = effects.loc[f, var]
        robust = cohort.loc[f, var]
        assert robust.robust and robust.all_campaigns and effect.concordant
        family = texts[f] if var != "RD" else "ChrB C-terminal domain (same family)"
        delta = math_numbers(f"{effect.points:+.2f} ({effect.low:.2f} to {effect.high:.2f})")
        rows.append([family, f"{VARIABLE[var]} ({effect.sites})", delta,
                     f"{robust.site_support:.0%}, {robust.support_block10:.0%}".replace("%", r"\%")])
        output.append(dict(family=f, contrast=var, matched_sites=effect.sites, percentage_points=effect.points,
                           ci_low=effect.low, ci_high=effect.high, site_support=robust.site_support,
                           block6_support=robust.block_support, block10_support=robust.support_block10,
                           joint_gate=robust.robust, all_campaign_omissions=robust.all_campaigns,
                           species=robust.species, occurrences=robust.occurrences))
    pd.DataFrame(output).to_csv(OUT / "paired_locus_evidence.tsv", sep="\t", index=False, float_format="%.8g")
    write_rows(OUT / "paired_loci_rows.tex", rows)
    return rows


def transect(result, conv):
    loci = oriented(result / "loci_three_families_genes.tsv.gz", [DUF4212])
    n = loci[loci.relative_offset.eq(1) & loci.same_strand]
    assert len(loci[loci.relative_offset.eq(0)]) == 269
    hits = n[n.family.isin([ACTP_A, ACTP_B])]
    assert hits.family.value_counts().to_dict() == {ACTP_A: 113, ACTP_B: 113}
    assert int(n.pfam.eq("SSF").sum()) == 215
    assert hits[hits.pfam.eq("SSF")].family.value_counts().to_dict() == {ACTP_A: 104, ACTP_B: 106}
    hits.to_csv(OUT / "actp_neighbour_occurrences.tsv", index=False, sep="\t")
    g = conv[conv.variable.eq("km")].set_index("family")
    t = read(result / "habitat_tests_by_family.tsv.gz").set_index("family")
    perm = read(result / "rp_real.tsv.gz").set_index("og")
    labels = {
        DUF4212: "DUF4212", DUF7990: "DUF7990", ADH: "Alcohol dehydrogenase neighbour",
        ACTP_A: "ActP A (113/269)", ACTP_B: "ActP B (113/269)",
    }
    gates = {
        "known_batch": "known batches", "within_batch": "within batch",
        "pass90": "quality filter (two tests)", "pass90_three": "quality filter (three tests)",
        "growth90": "growth control (quality-filtered)", "refined": "95\\%-identity mapping",
    }
    rows = []
    numeric = []
    for family, label in labels.items():
        h = t.loc[family]
        p = perm.loc[family]
        v = g.loc[family] if family in g.index else None
        failure = [] if v is None else [value for key, value in gates.items() if not bool(v[key])]
        gate_label = ", ".join(failure) or "None"
        site_block = f"{v.site_support:.0%}, {v.support_block10:.0%}".replace("%", r"\%") if v is not None else "Unavailable"
        if family == ACTP_B:
            assert h.q_km_tree > .05 and p.q_km > .05
            gate_label = "Tree and permutation tests failed"
        eq_expr = lambda x: f"{x:.3g}" if x >= 0.001 else f"{x:.2g}"
        rows.append([label, site_block, f"{eq_expr(h.q_km_tree)}, {eq_expr(p.q_km)}", gate_label])
        numeric.append(dict(
            family=family, label=label, adjacent_occurrences=len(hits[hits.family.eq(family)]) if family in [ACTP_A, ACTP_B] else "",
            adjacent_with_gene_K14393=int(hits[hits.family.eq(family)].ko.eq("ko:K14393").sum()) if family in [ACTP_A, ACTP_B] else "",
            overall_focal_occurrences=269 if family in [ACTP_A, ACTP_B] else "",
            consensus_ko=h.ko, carrier_species=h.n_species, screen_q=h.q_km, tree_q=h.q_km_tree, permutation_q=p.q_km,
            site_support=None if v is None else v.site_support, block6_support=None if v is None else v.block_support,
            block10_support=None if v is None else v.support_block10, robust=False if v is None else v.robust,
            **{gate: None if v is None else v[gate] for gate in gates},
        ))
    pd.DataFrame(numeric).to_csv(OUT / "transect_locus_evidence.tsv", sep="\t", index=False)
    write_rows(OUT / "transect_loci_rows.tex", rows)
    return rows


def table(paired_rows, transect_rows):
    header = r"""\begin{table}[t]
\centering\footnotesize
\caption{\textbf{Gene context and sensitivity of paired and transect habitat markers.}
Top, root-adjacent soil (R) is compared with surface (S) or shallow subsurface (D) soil
from the same site, visit, extraction kit, library kit and sequencing run. Differences
are means across matched sites in the percentage of the community represented by carrier
genomes, with 95\% site-bootstrap intervals. Both paired families pass the combined sensitivity
criteria, including leaving out each campaign in turn. Counts in the locus descriptions are
occurrences of the focal family with the indicated same-strand neighbour.
Bottom, the two distinct ActP families both have consensus KEGG orthologue K14393. Each
directly follows DUF4212 on the same strand in 113 of 269 DUF4212 occurrences. Under repeated-site eligibility, site and
ten-site block support are the percentages of resamples in which the screen and phylogenetic
contrast both retain the association and its direction. The block criterion is at least 90\%.
The tree and permutation columns give adjusted $P$ values for the original transect tests.
The remaining failed checks list the batch, quality, growth and mapping sensitivity fits.
ActP A and B have 104 and 106 adjacent SSF annotations, respectively. Family identifiers are provided in the transect locus evidence table in the analysis package.}
\label{tab:pairedloci}
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{@{}>{\raggedright\arraybackslash}p{5.0cm}lrr@{}}
\toprule
Focal family and neighbour & Contrast (sites) & Difference (points) & Site, block \\
\midrule
"""
    middle = r"""\bottomrule
\end{tabular}
\vspace{0.6em}

\begin{tabular}{@{}>{\raggedright\arraybackslash}p{3.05cm}ll>{\raggedright\arraybackslash}p{5.0cm}@{}}
\toprule
Family & Site, block & Tree, permutation $q$ & Other failed checks \\
\midrule
"""
    footer = "\\bottomrule\n\\end{tabular}\n\\end{table}\n"
    body = lambda rows: "\n".join(" & ".join(r) + r" \\" for r in rows) + "\n"
    (OUT / "locus_context_table.tex").write_text(header + body(paired_rows) + middle + body(transect_rows) + footer)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review-root", type=Path, default=REVIEW)
    path = parser.parse_args().review_root
    result = path / "sorting_draft/results"
    shortlist(path, result)
    convergence = read(path / "revision/convergence.tsv", low_memory=False)
    paired_effects = read(path / "revision/paired.tsv")
    a = paired(result, convergence, paired_effects)
    b = transect(result, convergence)
    table(a, b)


if __name__ == "__main__":
    main()
