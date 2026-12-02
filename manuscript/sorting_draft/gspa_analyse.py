#!/usr/bin/env python3
"""What the GSPA function atlas v1 (release 2026-11-27) says about the paper's protein families.

Inputs (paths as arguments, see the command below):
  WORK/atlas_reps.tsv, WORK/fqc.tsv.gz, WORK/ann.tsv.gz, WORK/names.tsv.gz  (gspa_resolve.py + DuckDB export)
  MAP/best_hits.tsv.gz, MAP/member_route.tsv.gz, MAP/q/query_sets.tsv, MAP/q/paper_families_nspecies.tsv.gz
  RES = sorting_draft/results  (habitat_marker_candidates, habitat_tests_by_family, neighbour_calls_by_family,
        shortlist/shortlist_stable_three_test.tsv, shortlist/shortlist_unassigned_literature.tsv)
  EXPLORE = folder with og_by_species.tsv.gz, taxonomy_r232.tsv, og_annot.tsv.gz
  EMAPPER = eggNOG-mapper 2.1.12 annotations (eq.emapper.annotations) used for the term -> COG category map
  THERMO = folder with thermo_2135_genes.tsv (gene id, SignalP-based exported flag)
  BENCH = the atlas benchmark_tier1_to_tier4_report.json
Outputs in OUT (all small TSV/TXT, plus gspa_shortlist_unassigned_40.tex and the mapping table).

Definitions
  Mapping rules: primary = identity >= 0.5 and coverage >= 0.8 of both sequences; loose = 0.3 / 0.7.
  "EQ" = atlas universe EQ (canonical Empty Quarter dark representatives); "any" = best hit by bit score in
  any of the three universes (EQ, ATB, add5875).
  Function statement = ontology GO_MF, GO_BP, KO, EC3, EC4, KEGG_PATHWAY, KEGG_MODULE, CURATED_SYSTEM or
  NONENZ_SYSTEM at Tier 1-4 (all atlas statements have p_cal >= 0.5). GO_CC (TMbed) = localisation only;
  MGE_CLASS (geNomad) reported separately.
  Channel classes from channels_evidence: "Ch1" = Ch1_* (Pfam2GO, eggNOG, TIGRFAM, HAMAP, SFLD: database
  transfer), "Ch1B" = Ch1B_* (CLEAN, DeepGO-PlusPlus, Foldseek active site: learned or structural),
  "context" = Ch2_* (SpaceDust same homology group, sequence/structure), Ch3_MGnify18* (metagenomic consensus,
  excluded as possibly context-derived), Ch4_ObligateSwap* (swaps), Ch5_Unit_* (synteny units),
  Ch6_MissingStep_NOGD, Ch7_PfamPool:* (syntenic consensus), "Ch8" = Ch8_* (specialised databases).
  Question 2 uses only statements whose channels contain no "context" token.
Permutations: 1,000, numpy default_rng(20261202).
Command used:
  python gspa_analyse.py WORK MAP RES EXPLORE EMAPPER THERMO BENCH OUT [GO_OBO]
"""
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

WORK, MAP, RES, EXPLORE, EMAPPER, THERMO, BENCH, OUT = [Path(x) for x in sys.argv[1:9]]
GO_OBO = Path(sys.argv[9]) if len(sys.argv) > 9 else None  # optional: GO term names for GO statements
OUT.mkdir(parents=True, exist_ok=True)
FUNC = ["GO_MF", "GO_BP", "KO", "EC3", "EC4", "KEGG_PATHWAY", "KEGG_MODULE", "CURATED_SYSTEM", "NONENZ_SYSTEM"]
TIERS = ["Tier1_Platinum", "Tier2_Gold", "Tier3_Silver", "Tier4_Bronze"]
TIER_N = {t: i + 1 for i, t in enumerate(TIERS)}
UNI = {"EQ": "EQ", "ATB": "ATB", "ADD": "add5875"}
REPORT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REPORT.append(s)


def chan_class(tok):
    if tok.startswith("Ch1B_"):
        return "Ch1B"
    if tok.startswith("Ch1_"):
        return "Ch1"
    if tok.startswith("Ch8_"):
        return "Ch8"
    if re.match(r"Ch[2-7]", tok):
        return "context"
    return "other"


def tokens(ev):
    out = []
    for t in str(ev).split(";"):
        t = t.strip()
        if not t:
            continue
        t = re.sub(r":[0-9.]+$", "", t)
        t = re.sub(r"PfamPool:.*", "PfamPool", t)
        out.append(t)
    return out


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


# ---------------------------------------------------------------- atlas tables
reps = pd.read_csv(WORK / "atlas_reps.tsv", sep="\t", dtype=str, keep_default_na=False)
fqc = pd.read_csv(WORK / "fqc.tsv.gz", sep="\t", dtype={"fam_id": str, "rep_id": str}, keep_default_na=False)
ann = pd.read_csv(WORK / "ann.tsv.gz", sep="\t", dtype={"fam_id": str, "term": str}, keep_default_na=False)
names = pd.read_csv(WORK / "names.tsv.gz", sep="\t", dtype=str, keep_default_na=False).sort_values(["ontology", "term", "go_term"])
say(f"atlas reps hit {len(reps)}; family_qc rows {len(fqc)}; statements {len(ann)}")
atb_rep2fam = dict(zip(fqc.loc[fqc.universe == "ATB", "rep_id"], fqc.loc[fqc.universe == "ATB", "fam_id"]))
rep2fam = {}
for u, r, f in reps[["universe", "rep_id", "fam_guess"]].itertuples(index=False):
    rep2fam[(u, r)] = atb_rep2fam.get(r, "") if u == "ATB" else f
fqc_i = fqc.drop_duplicates("fam_id").set_index("fam_id")
say("tiers present:", dict(Counter(ann.tier)))
say("ontology examples:", {o: list(ann.loc[ann.ontology == o, "term"].head(2)) for o in sorted(ann.ontology.unique())})

ann["tok"] = ann.channels_evidence.map(tokens)
ann["classes"] = ann.tok.map(lambda ts: frozenset(chan_class(t) for t in ts))
ann["is_func"] = ann.ontology.isin(FUNC)
ann["tier_n"] = ann.tier.map(TIER_N).fillna(9).astype(int)
name_map = {}
for o, t, g, gn in names[["ontology", "term", "go_term", "go_name"]].itertuples(index=False):
    if gn and (o, t) not in name_map:
        name_map[(o, t)] = gn
if GO_OBO and GO_OBO.exists():
    _id = None
    for line in open(GO_OBO):
        if line.startswith("id: GO:"):
            _id = line[4:].strip()
        elif line.startswith("name: ") and _id:
            for o in ("GO_MF", "GO_BP", "GO_CC"):
                name_map.setdefault((o, _id), line[6:].strip())
            _id = None
func = ann[ann.is_func & (ann.tier_n <= 4)].copy()

# per atlas family summaries (best statement = lowest tier, then highest p_cal)
func = func.sort_values(["fam_id", "tier_n", "p_cal", "best_channel", "ontology", "term"],
                        ascending=[True, True, False, True, True, True], kind="mergesort")  # deterministic ties
func["f_ch1only"] = func.classes.map(lambda c: c <= {"Ch1"}).astype(int)
func["f_ch1b"] = func.classes.map(lambda c: "Ch1B" in c).astype(int)
func["f_ctx"] = func.classes.map(lambda c: "context" in c).astype(int)
func["f_ch8"] = func.classes.map(lambda c: "Ch8" in c).astype(int)
_best = func.drop_duplicates("fam_id").set_index("fam_id")
_agg = func.groupby("fam_id").agg(novel=("is_novel_vs_baseline", "max"), only_ch1=("f_ch1only", "min"),
                                  any_ch1b=("f_ch1b", "max"), any_context=("f_ctx", "max"), any_ch8=("f_ch8", "max"),
                                  onts=("ontology", lambda x: set(x)))
_fsdf = pd.DataFrame({"best_tier": _best.tier_n.astype(int), "best_ont": _best.ontology, "best_term": _best.term,
                      "best_p": _best.p_cal, "best_channel": _best.best_channel,
                      "best_novel": _best.is_novel_vs_baseline.astype(int),
                      "single_pillar_best": (_best.n_pillars <= 1).astype(int)}).join(_agg)
fs = _fsdf.to_dict("index")
say(f"atlas families with a Tier 1-4 function statement among those hit: {len(fs)}")
cc_fams = set(ann.loc[ann.ontology == "GO_CC", "fam_id"])
mge_fams = set(ann.loc[ann.ontology == "MGE_CLASS", "fam_id"])

# ---------------------------------------------------------------- mapping
bh = pd.read_csv(MAP / "best_hits.tsv.gz", sep="\t", dtype={"query": str, "target": str})
bh["fam"] = [rep2fam.get((u, t), "") for u, t in zip(bh.universe, bh.target)]
mr = pd.read_csv(MAP / "member_route.tsv.gz", sep="\t", dtype=str)
say(f"member route: {len(mr)} paper members are atlas EQ representatives; identical sequence {int((mr.same_sequence == '1').sum())}; "
    f"different {int((mr.same_sequence == '0').sum())}; paper sequence missing {int((mr.same_sequence == 'NA').sum())}")
mr = mr[mr.same_sequence == "1"].copy()
mr["fam"] = [rep2fam.get(("EQ", r), "") for r in mr.atlas_rep]
qs = pd.read_csv(MAP / "q/query_sets.tsv", sep="\t", dtype=str)
nsp = pd.read_csv(MAP / "q/paper_families_nspecies.tsv.gz", sep="\t", dtype={"family": str})
nsp_d = dict(zip(nsp.family, nsp.n_species))
say(f"paper families: {len(nsp)}; >= 5 species {int((nsp.n_species >= 5).sum())}; >= 20 species {int((nsp.n_species >= 20).sum())}")
say("query sets:", qs.groupby("set").sequence_found.agg(lambda x: f"{(x == '1').sum()}/{len(x)}").to_dict())


def pick(sub):
    """best row by bits -> dict query -> row"""
    sub = sub.sort_values("bits", ascending=False).drop_duplicates("query")
    return {q: r for q, r in zip(sub["query"], sub.to_dict("records"))}


MAPS = {
    "EQ_primary": pick(bh[(bh.universe == "EQ") & (bh.rule == "primary")]),
    "EQ_loose": pick(bh[(bh.universe == "EQ") & (bh.rule == "loose")]),
    "ATB_primary": pick(bh[(bh.universe == "ATB") & (bh.rule == "primary")]),
    "add5875_primary": pick(bh[(bh.universe == "ADD") & (bh.rule == "primary")]),
    "any_primary": pick(bh[bh.rule == "primary"]),
    "any_loose": pick(bh[bh.rule == "loose"]),
}
mem_fams = mr.groupby("paper_family").fam.agg(lambda x: sorted(set(x) - {""})).to_dict()
say("member route families (paper families with >= 1 member identical to an atlas EQ rep):", len(mem_fams))

# ---------------------------------------------------------------- paper sets
cand = pd.read_csv(RES / "habitat_marker_candidates.tsv.gz", sep="\t")
mk = cand[(cand.rp_q < 0.05) & (np.sign(cand.rp_t) == np.sign(cand.screen_t))].copy()
ht = pd.read_csv(RES / "habitat_tests_by_family.tsv.gz", sep="\t", low_memory=False)
nb = pd.read_csv(RES / "neighbour_calls_by_family.tsv.gz", sep="\t")
nbu = nb[nb.cls == "match but no function"]
SETS = {
    "habitat_markers": set(mk.family),
    "markers_unassigned": set(mk.loc[mk["class"] == "match, no function", "family"]),
    "stable_markers": set(mk.loc[mk.site_support >= 0.9, "family"]),
    "stable_unassigned": set(mk.loc[(mk.site_support >= 0.9) & (mk["class"] == "match, no function"), "family"]),
    "unassigned_ge20sp": set(ht.loc[ht.cls == "match, no function", "family"]),
    "assigned_ge20sp_reference": set(ht.loc[ht.cls == "known function", "family"]),
    "nb_unassigned_permissive": set(nbu.loc[(nbu.f >= 1) & (nbu.share >= 0.7), "og"]),
    "nb_unassigned_strict": set(nbu.loc[(nbu.f >= 2) & (nbu.share >= 0.9), "og"]),
}
for s in ["thermo_981_reps", "thermo_dark_exported_reps", "thermo_2135_genes"]:
    SETS[s] = set(qs.loc[qs.set == s, "query"])
SETS["all_families_ge5sp"] = {f for f, n in nsp_d.items() if n >= 5}
SETS["all_families_ge20sp"] = {f for f, n in nsp_d.items() if n >= 20}
say("set sizes:", {k: len(v) for k, v in SETS.items()})

# ---------------------------------------------------------------- Q1 coverage
rows, chan_rows, ont_rows = [], [], []
for sname, fams in SETS.items():
    for mname in ["EQ_primary", "EQ_loose", "ATB_primary", "add5875_primary", "any_primary", "any_loose", "EQ_member_route"]:
        if mname == "EQ_member_route":
            fam_of = {f: mem_fams[f] for f in fams if f in mem_fams}
        else:
            M = MAPS[mname]
            fam_of = {f: [M[f]["fam"]] for f in fams if f in M and M[f]["fam"]}
        n_map = len(fam_of)
        rec = Counter()
        bc = Counter()
        oc = Counter()
        short = 0
        for f, afs in fam_of.items():
            afs = [a for a in afs if a]
            if any(a in fqc_i.index and "SHORT_ORF" in fqc_i.at[a, "qc_flag"] for a in afs):
                short += 1
            hits = [fs[a] for a in afs if a in fs]
            if hits:
                h = min(hits, key=lambda x: (x["best_tier"], -x["best_p"]))
                rec["func_any"] += 1
                rec[f"best_tier{h['best_tier']}"] += 1
                rec["novel"] += max(x["novel"] for x in hits)
                rec["only_ch1"] += int(all(x["only_ch1"] for x in hits))
                rec["any_ch1b"] += max(x["any_ch1b"] for x in hits)
                rec["any_context"] += max(x["any_context"] for x in hits)
                rec["any_ch8"] += max(x["any_ch8"] for x in hits)
                rec["best_single_pillar"] += h["single_pillar_best"]
                rec["tier12"] += int(h["best_tier"] <= 2)
                bc[h["best_channel"] if not h["best_channel"].startswith("Ch7_PfamPool") else "Ch7_PfamPool"] += 1
                rec["bestcls_" + chan_class(h["best_channel"])] += 1
                for o in set().union(*[x["onts"] for x in hits]):
                    oc[o] += 1
            elif any(a in cc_fams for a in afs):
                rec["localisation_only"] += 1
            if any(a in mge_fams for a in afs):
                rec["mge_class"] += 1
        row = dict(set=sname, n_set=len(fams), mapping=mname, n_mapped=n_map, short_orf_mapped=short)
        for k in ["func_any", "best_tier1", "best_tier2", "best_tier3", "best_tier4", "tier12", "novel", "only_ch1",
                  "any_ch1b", "any_context", "any_ch8", "best_single_pillar", "localisation_only", "mge_class",
                  "bestcls_Ch1", "bestcls_Ch1B", "bestcls_context", "bestcls_Ch8"]:
            row[k] = rec[k]
        rows.append(row)
        for k, v in bc.items():
            chan_rows.append(dict(set=sname, mapping=mname, best_channel=k, n_families=v))
        for k, v in oc.items():
            ont_rows.append(dict(set=sname, mapping=mname, ontology=k, n_families=v))
q1 = pd.DataFrame(rows)
q1.to_csv(OUT / "q1_coverage.tsv", sep="\t", index=False)
pd.DataFrame(chan_rows).sort_values(["set", "mapping", "n_families"], ascending=[True, True, False]).to_csv(OUT / "q1_best_channel.tsv", sep="\t", index=False)
pd.DataFrame(ont_rows).sort_values(["set", "mapping", "n_families"], ascending=[True, True, False]).to_csv(OUT / "q1_ontology.tsv", sep="\t", index=False)
say("\n== Q1 coverage ==")
say(q1.to_string(index=False))

# mapping table for families in >= 20 species
m20 = [f for f, n in nsp_d.items() if n >= 20]
mt = []
for f in m20:
    r = dict(family=f, n_species=nsp_d[f])
    for mname in ["EQ_primary", "EQ_loose", "any_primary", "any_loose"]:
        h = MAPS[mname].get(f)
        r[f"{mname}_fam"] = h["fam"] if h else ""
        r[f"{mname}_universe"] = UNI.get(h["universe"], "") if h else ""
        r[f"{mname}_ident"] = h["fident"] if h else ""
        r[f"{mname}_qcov"] = h["qcov"] if h else ""
        r[f"{mname}_tcov"] = h["tcov"] if h else ""
    r["EQ_member_route_fams"] = ",".join(mem_fams.get(f, [])[:20])
    r["EQ_member_route_n"] = len(mem_fams.get(f, []))
    mt.append(r)
pd.DataFrame(mt).to_csv(OUT / "gspa_mapping_families_ge20sp.tsv.gz", sep="\t", index=False, compression="gzip")

# ---------------------------------------------------------------- Q2 neighbour categories
say("\n== Q2 neighbour categories against GSPA ==")
# term -> COG category map from eggNOG-mapper annotations (one count per protein, multi-letter categories split)
term_cat = defaultdict(Counter)
ko_desc = defaultdict(Counter)
n_prot = 0
with open(EMAPPER) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 12:
            continue
        cog = p[6]
        if cog in ("-", "") or cog == "S":
            continue
        letters = [c for c in cog if c.isalpha()]
        w = 1.0 / len(letters)
        terms = set()
        for g in p[9].split(","):
            if g.startswith("GO:"):
                terms.add(("GO", g))
        for e in p[10].split(","):
            if e and e != "-":
                terms.add(("EC4", e))
                terms.add(("EC3", ".".join(e.split(".")[:3])))
        for k in p[11].split(","):
            if k.startswith("ko:"):
                terms.add(("KO", k[3:]))
                if sum(ko_desc[k[3:]].values()) < 50:
                    ko_desc[k[3:]][(p[8] if p[8] != "-" else "") + "|" + p[7][:60]] += 1
        if not terms:
            continue
        n_prot += 1
        for t in terms:
            for c in letters:
                term_cat[t][c] += w
say(f"term map from {n_prot} eggNOG-annotated proteins with a COG category other than S; terms {len(term_cat)}")
MIN_N, MAIN_SHARE, LENIENT_SHARE = 5, 0.5, 0.25


def norm_term(ont, term):
    t = str(term)
    if ont in ("GO_MF", "GO_BP"):
        return ("GO", t)
    if ont == "KO":
        return ("KO", t.replace("ko:", ""))
    if ont in ("EC3", "EC4"):
        t = t.replace("EC:", "")
        parts = [x for x in t.split(".") if x not in ("-", "")]
        return ("EC3", ".".join(parts[:3])) if ont == "EC3" else ("EC4", ".".join(parts[:4]))
    return None


def implied(ont, term):
    k = norm_term(ont, term)
    if k is None or k not in term_cat:
        return None, set()
    c = term_cat[k]
    tot = sum(c.values())
    if tot < MIN_N:
        return None, set()
    main, mv = c.most_common(1)[0]
    lenient = {x for x, v in c.items() if v / tot >= LENIENT_SHARE}
    return (main if mv / tot >= MAIN_SHARE else None), lenient


tm_rows = []
for (kind, t), c in term_cat.items():
    tot = sum(c.values())
    if tot >= MIN_N:
        main, mv = c.most_common(1)[0]
        tm_rows.append(dict(kind=kind, term=t, n_proteins=round(tot, 1), main_category=main, main_share=round(mv / tot, 3),
                            categories=";".join(f"{x}:{v / tot:.2f}" for x, v in c.most_common(4))))
pd.DataFrame(tm_rows).sort_values(["kind", "term"]).to_csv(OUT / "q2_term_to_cog_map.tsv.gz", sep="\t", index=False, compression="gzip")
# cross-check of KO map against og_annot (paper families: COG category and KO of the representative)
oa = pd.read_csv(EXPLORE / "og_annot.tsv.gz", sep="\t", header=0, names=["og", "dark", "n_genera", "cog", "ko", "pfam", "desc", "desc2"], dtype=str)
oa = oa[(oa.ko.str.startswith("ko:", na=False)) & (oa.cog.str.len() == 1) & (oa.cog != "S")]
agree = tot = 0
for c, k in zip(oa.cog, oa.ko):
    m_, _ = implied("KO", k.split(",")[0])
    if m_:
        tot += 1
        agree += m_ == c
say(f"KO map check on paper families with one COG letter and a KO: main category equals the family's category for {agree}/{tot}")

Q2_ONT = ["GO_MF", "GO_BP", "KO", "EC3", "EC4"]
kept_tokens, dropped_tokens = Counter(), Counter()
for ts in ann.tok:
    for t in ts:
        (dropped_tokens if chan_class(t) == "context" else kept_tokens)[t] += 1
say("channels kept for Q2:", sorted(kept_tokens))
say("channels excluded for Q2 (context):", sorted(dropped_tokens))


nc = func[(func.f_ctx == 0) & func.ontology.isin(Q2_ONT)][["fam_id", "ontology", "term", "p_cal", "tier_n", "best_channel"]].copy()
_imp = {k: implied(*k) for k in set(zip(nc.ontology, nc.term))}
nc["main"] = [_imp[k][0] for k in zip(nc.ontology, nc.term)]
nc["len"] = [_imp[k][1] for k in zip(nc.ontology, nc.term)]
say(f"Q2 non-context statements (GO_MF, GO_BP, KO, EC3, EC4) on hit families: {len(nc)}; with a main implied category "
    f"{int(nc.main.notna().sum())}; with any implied category {int(nc.len.map(len).gt(0).sum())}")
_ncm = nc[nc.main.notna()].sort_values(["fam_id", "tier_n", "p_cal", "best_channel", "ontology", "term"],
                                       ascending=[True, True, False, True, True, True], kind="mergesort").drop_duplicates("fam_id")
NC_MAIN = {f: (m_, int(t)) for f, m_, t in zip(_ncm.fam_id, _ncm.main, _ncm.tier_n)}
NC_CH = dict(zip(_ncm.fam_id, _ncm.best_channel))
NC_LEN = nc.groupby("fam_id").len.agg(lambda x: set().union(*x)).to_dict()
NC_TIER = nc.groupby("fam_id").tier_n.min().to_dict()


def gspa_category(afams):
    """best non-context statement with a main implied category, and union of lenient categories"""
    best, tier, lenient_all, ch = None, None, set(), ""
    for a in afams:
        lenient_all |= NC_LEN.get(a, set())
        if a in NC_MAIN and (tier is None or NC_MAIN[a][1] < tier):
            best, tier = NC_MAIN[a]
            ch = NC_CH[a]
    if best is None and lenient_all:
        tier = min(NC_TIER[a] for a in afams if a in NC_TIER)
    return best, lenient_all, tier, ch


# main phylum and size class of each family
tax = pd.read_csv(EXPLORE / "taxonomy_r232.tsv", sep="\t", dtype=str)
phy = {g: (re.search(r"p__([^;]*)", c).group(1) if isinstance(c, str) and "p__" in c else "NA")
       for g, c in zip(tax.genome, tax.canonical_gtdb_r232_classification)}
need = set(nb.og)
main_phy = {}
with gzip.open(EXPLORE / "og_by_species.tsv.gz", "rt") as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[0] in need and len(p) > 2:
            main_phy[p[0]] = Counter(phy.get(s, "NA") for s in p[2].split(",")).most_common(1)[0][0]


def size_class(n):
    return 0 if n < 10 else 1 if n < 20 else 2 if n < 50 else 3 if n < 100 else 4


rng = np.random.default_rng(20261202)
q2rows = []


def compare(label, fams_df, mapname, truth_col="pcat"):
    recs = []
    for og, pc in zip(fams_df.og, fams_df[truth_col]):
        if mapname == "EQ_member_route":
            afs = mem_fams.get(og, [])
        else:
            h = MAPS[mapname].get(og)
            afs = [h["fam"]] if h and h["fam"] else []
        if not afs:
            continue
        m_, l_, tn, ch = gspa_category(afs)
        if m_ is None and not l_:
            continue
        recs.append(dict(og=og, nb=pc, gspa=m_, lenient=l_, tier=tn, channel=ch, phy=main_phy.get(og, "NA"),
                         sc=size_class(nsp_d.get(og, 0))))
    d = pd.DataFrame(recs)
    out = []
    if d.empty:
        out.append(dict(comparison=label, mapping=mapname, subset="all", n=0))
        return out
    for sub, dd in [("all", d), ("tier1-2", d[d.tier <= 2]), ("tier3-4", d[d.tier >= 3])]:
        dm = dd[dd.gspa.notna()].reset_index(drop=True)
        n = len(dm)
        k = int((dm.gspa == dm.nb).sum()) if n else 0
        nl = len(dd)
        kl = int(sum(nbv in lv for nbv, lv in zip(dd.nb, dd.lenient)))
        lo, hi = wilson(k, n)
        lol, hil = wilson(kl, nl)
        perm = permk = []
        if n >= 10:
            strata = dm.groupby(["phy", "sc"]).indices
            g = dm.gspa.to_numpy()
            nbv = dm.nb.to_numpy()
            perm = []
            for _ in range(1000):
                gp = g.copy()
                for idx in strata.values():
                    gp[idx] = g[rng.permutation(idx)]
                perm.append((gp == nbv).mean())
            perm = np.array(perm)
        n_ch1 = int(dm.channel.map(lambda c: chan_class(c) == "Ch1").sum()) if n else 0
        k_ch1 = int(((dm.gspa == dm.nb) & dm.channel.map(lambda c: chan_class(c) == "Ch1")).sum()) if n else 0
        out.append(dict(comparison=label, mapping=mapname, subset=sub, n=n, agree=k, share=k / n if n else np.nan,
                        n_best_db_channel=n_ch1, agree_best_db_channel=k_ch1,
                        ci_low=lo, ci_high=hi, chance_mean=float(np.mean(perm)) if len(perm) else np.nan,
                        chance_p975=float(np.quantile(perm, 0.975)) if len(perm) else np.nan,
                        p_perm=float((np.sum(perm >= k / n) + 1) / (len(perm) + 1)) if len(perm) else np.nan,
                        n_lenient=nl, agree_lenient=kl, share_lenient=kl / nl if nl else np.nan,
                        ci_low_lenient=lol, ci_high_lenient=hil))
    d.assign(lenient=d.lenient.map(lambda s: "".join(sorted(s)))).to_csv(
        OUT / f"q2_pairs_{label}_{mapname}.tsv.gz", sep="\t", index=False, compression="gzip")
    return out


nb_perm = nbu[(nbu.f >= 1) & (nbu.share >= 0.7)]
nb_strict = nbu[(nbu.f >= 2) & (nbu.share >= 0.9)]
nbk = nb[nb.cls == "known function"]
for mapname in ["EQ_primary", "any_primary", "any_loose", "EQ_member_route"]:
    q2rows += compare("unassigned_permissive", nb_perm, mapname)
    q2rows += compare("unassigned_strict", nb_strict, mapname)
# control: function-assigned test families (true category known); GSPA vs neighbour call and GSPA vs true category
ctrl_p = nbk[(nbk.f >= 1) & (nbk.share >= 0.7) & nbk["true"].astype(str).str.len().eq(1)]
ctrl_s = nbk[(nbk.f >= 2) & (nbk.share >= 0.9) & nbk["true"].astype(str).str.len().eq(1)]
for mapname in ["any_primary"]:
    q2rows += compare("assigned_permissive_vs_neighbour", ctrl_p, mapname)
    q2rows += compare("assigned_permissive_vs_true", ctrl_p, mapname, truth_col="true")
    q2rows += compare("assigned_strict_vs_neighbour", ctrl_s, mapname)
    q2rows += compare("assigned_strict_vs_true", ctrl_s, mapname, truth_col="true")
q2 = pd.DataFrame(q2rows)
q2.to_csv(OUT / "q2_neighbour_vs_gspa.tsv", sep="\t", index=False)
say(q2.to_string(index=False))

# ---------------------------------------------------------------- Q3 shortlist
say("\n== Q3 shortlist ==")
sl = pd.read_csv(RES / "shortlist/shortlist_stable_three_test.tsv", sep="\t")


def best_map(f):
    for mname in ["EQ_primary", "any_primary", "EQ_loose", "any_loose"]:
        h = MAPS[mname].get(f)
        if h and h["fam"]:
            return mname, h
    if f in mem_fams and mem_fams[f]:
        return "EQ_member_route", dict(fam=mem_fams[f][0], universe="EQ", fident=1.0, qcov=float("nan"), tcov=float("nan"))
    return "", None


def term_name(o, t):
    return name_map.get((o, t), "")


cols = []
for f in sl.family:
    mname, h = best_map(f)
    r = dict(gspa_mapping=mname)
    if h:
        a = h["fam"]
        r.update(gspa_atlas_family=a, gspa_universe=UNI.get(h["universe"], h["universe"]), gspa_ident=h["fident"],
                 gspa_qcov=h["qcov"], gspa_tcov=h["tcov"])
        q = fqc_i.loc[a] if a in fqc_i.index else None
        if q is not None:
            r.update(gspa_rep_len=q.aa_len, gspa_qc_flag=q.qc_flag, gspa_tmbed=q.tmbed_loc, gspa_has_sp=q.has_sp, gspa_n_tmh=q.n_tmh)
        if a in fs:
            x = fs[a]
            r.update(gspa_term=x["best_term"], gspa_term_name=term_name(x["best_ont"], x["best_term"]), gspa_ontology=x["best_ont"],
                     gspa_tier=x["best_tier"], gspa_p_cal=round(x["best_p"], 3), gspa_best_channel=x["best_channel"],
                     gspa_novel=x["best_novel"], gspa_only_ch1=x["only_ch1"])
    cols.append(r)
sx = pd.concat([sl.reset_index(drop=True), pd.DataFrame(cols)], axis=1)
sx.to_csv(OUT / "gspa_shortlist_stable_three_test.tsv", sep="\t", index=False)
u = sx[sx["class"] != "known function"]
say(f"shortlist rows {len(sx)} (unassigned rows {len(u)}, families {u.family.nunique()}); mapped rows {(sx.gspa_mapping != '').sum()}; "
    f"unassigned rows mapped {(u.gspa_mapping != '').sum()}; with a function statement {u.gspa_term.notna().sum() if 'gspa_term' in u else 0}")

# LaTeX table, as shortlist_tex.py with one added GSPA column
L = pd.read_csv(RES / "shortlist/shortlist_unassigned_literature.tsv", sep="\t").set_index("family")
short = {"RS": "R/S", "RD": "R/D", "DS": "D/S", "km": "km"}
end = {"+": {"RS": "R", "RD": "R", "DS": "D", "km": "east"}, "-": {"RS": "S", "RD": "D", "DS": "S", "km": "west"}}


def dom(f):
    d = L.at[f, "pfam_tigrfam_2026"]
    if d.startswith("none"):
        return "--"
    first = [x.split(" ")[0] for x in d.split(", ") if not x.startswith("TIGR")]
    return (first[0] if first else d.split(" ")[0]).replace("_", "\\_")


def tex_escape(s):
    return str(s).replace("\\", "").replace("_", "\\_").replace("%", "\\%").replace("&", "\\&").replace("#", "\\#")


CLS_TEX = {"Ch1": "db", "Ch1B": "ml", "context": "ctx", "Ch8": "db"}


def gcol(r):
    if not r.get("gspa_mapping"):
        return "n.m."
    star = "*" if "loose" in r["gspa_mapping"] else ""
    loc = {"SP": "SP", "TMH": "TM", "TMB": "TMB", "GLOBULAR": "glob.", "SP_TMH": "SP+TM"}.get(str(r.get("gspa_tmbed", "")), str(r.get("gspa_tmbed", "")))
    if isinstance(r.get("gspa_term"), str) and r.get("gspa_term"):
        nm = r.get("gspa_term_name") or ""
        if not nm and r["gspa_ontology"] == "KO" and r["gspa_term"] in ko_desc:
            cands = [k.split("|", 1) for k, _ in ko_desc[r["gspa_term"]].most_common()]
            gns = [g for g, _ in cands if g]
            nm = f"{r['gspa_term']} {gns[0] if gns else cands[0][1]}"
        nm = nm or r["gspa_term"]
        nm = nm if len(nm) <= 24 else nm[:23] + "."
        return f"{tex_escape(nm)} (T{int(r['gspa_tier'])}, {CLS_TEX.get(chan_class(r['gspa_best_channel']), '')}); {loc}{star}"
    return f"--; {loc}{star}"


u = u.copy()
u["vk"] = u.variable.map({"RS": 0, "RD": 1, "DS": 2, "km": 3})
u = u.sort_values(["vk", "direction", "screen_t"], key=lambda x: x if x.name != "screen_t" else -x.abs())
lines = ["\\begin{table}[p]", "\\centering\\scriptsize",
         "\\caption{Function-unassigned habitat markers supported by the screen, the tree test and the robust permutation test "
         "for the same variable and direction, and returned by both of the first two tests in at least 90\\% of 100 draws of sites "
         "(40 families, 45 family--variable pairs). Variable: R/S root-adjacent against surface, R/D root-adjacent against "
         "subsurface, km position on the west--east transect; in brackets the compartment (R root-adjacent, S surface, D subsurface) "
         "or end of the transect where carriers are more frequent. Module: families whose carrier sets overlap (Jaccard index "
         "$\\geq 0.3$, single linkage); the 40 families form 38 modules. Domain: Pfam or TIGRFAM match of the representative "
         "($E\\leq10^{-3}$). Lit.: i, a function has been proposed in the literature; ii, domain known without a functional study; "
         "iii, no domain. GSPA: best function statement of the GSPA atlas v1 (release 2026-11-27) for the atlas family whose "
         "representative matches the family representative with at least 50\\% identity over 80\\% of both sequences "
         "(* at least 30\\% over 70\\%), with its confidence tier (T1 highest to T4) and evidence (db, transfer from a "
         "domain or orthologue database; ml, learned or structural predictor; ctx, genomic context), and the TMbed "
         "localisation of the atlas representative (SP signal peptide, TM transmembrane helix, glob. globular); --, no "
         "function statement.}",
         "\\label{tab:shortlist}", "\\begin{tabular}{@{}llrrrrlll@{}}", "\\toprule",
         "Module & Variable & \\multicolumn{3}{c}{$t$: screen, tree, permutation} & Sites & Species (phyla) & Domain (Lit.) & GSPA\\\\",
         "\\midrule"]
for _, r in u.iterrows():
    lines.append(f"{r.cooc_group} & {short[r.variable]} ({end[r.direction][r.variable]}) & {r.screen_t:.1f} & {r.tree_t:.1f} & "
                 f"{r.rp_t:.1f} & {r.site_support * 100:.0f}\\% & {r.species} ({r.phyla}) & {dom(r.family)} ({L.at[r.family, 'lit_class']}) & "
                 f"{gcol(r.to_dict())}\\\\")
lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
open(OUT / "gspa_shortlist_unassigned_40.tex", "w").write("\n".join(lines) + "\n")

# worked examples: every statement
EX = {"DUF4212": "V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33",
      "DUF7990": "V57PRr2__self_SemiBin_108::V57PRr2_115942_2",
      "ADH_neighbour_no_domain": "48PRr1__SemiBin_201::48PRr1_1365832_18"}
with open(OUT / "worked_examples.txt", "w") as fo:
    for lab, f in EX.items():
        fo.write(f"## {lab} {f} (n_species {nsp_d.get(f)})\n")
        for mname in ["EQ_primary", "EQ_loose", "ATB_primary", "add5875_primary", "any_loose"]:
            h = MAPS[mname].get(f)
            fo.write(f"  {mname}: {h['fam'] + ' ' + h['target'] + ' id ' + str(h['fident']) + ' qcov ' + str(h['qcov']) + ' tcov ' + str(h['tcov']) if h else '-'}\n")
        fo.write(f"  member route atlas EQ families: {mem_fams.get(f, [])[:10]} (n {len(mem_fams.get(f, []))})\n")
        afs = set(mem_fams.get(f, []))
        for mname in ["EQ_primary", "EQ_loose", "ATB_primary", "add5875_primary", "any_loose"]:
            h = MAPS[mname].get(f)
            if h and h["fam"]:
                afs.add(h["fam"])
        for a in sorted(afs):
            if a in fqc_i.index:
                q = fqc_i.loc[a]
                fo.write(f"  atlas {a} [{q.universe}] len {q.aa_len} qc {q.qc_flag} TMbed {q.tmbed_loc} SP {q.has_sp} TMH {q.n_tmh} best_noncc {q.best_tier_functional_noncc}\n")
            g = ann[ann.fam_id == a].sort_values("p_cal", ascending=False)
            for o, t, p, tr, bc, ev, nov in zip(g.ontology, g.term, g.p_cal, g.tier, g.best_channel, g.channels_evidence, g.is_novel_vs_baseline):
                fo.write(f"    {o}\t{t}\t{term_name(o, t)}\t{tr}\tp={p:.3f}\t{bc}\t{ev}\tnovel={nov}\n")
        fo.write("\n")
say(open(OUT / "worked_examples.txt").read())

# ---------------------------------------------------------------- Q4 Thermoplasmatota
say("\n== Q4 Thermoplasmatota ==")
th = pd.read_csv(THERMO / "thermo_2135_genes.tsv", sep="\t", header=None, names=["gene", "exported"])
th_exp = dict(zip(th.gene, th.exported.astype(str) == "True"))
q4 = []
for sname in ["thermo_981_reps", "thermo_dark_exported_reps", "thermo_2135_genes"]:
    fams = SETS[sname]
    found = set(qs.loc[(qs.set == sname) & (qs.sequence_found == "1"), "query"])
    for mname in ["EQ_primary", "EQ_loose", "any_primary", "any_loose", "EQ_member_route"]:
        if mname == "EQ_member_route":
            fam_of = {}
            mm = mr[mr.member.isin(fams)]
            fam_of = {m: [a] for m, a in zip(mm.member, mm.fam) if a}
        else:
            fam_of = {f: MAPS[mname][f]["fam"] for f in fams if f in MAPS[mname] and MAPS[mname][f]["fam"]}
            fam_of = {f: [a] for f, a in fam_of.items()}
        rec = Counter()
        chans = Counter()
        conf = Counter()
        for f, afs in fam_of.items():
            a = afs[0]
            if a in fs:
                x = fs[a]
                rec["func_any"] += 1
                rec[f"tier{x['best_tier']}"] += 1
                rec["only_ch1"] += x["only_ch1"]
                rec["novel"] += x["novel"]
                chans[x["best_channel"] if not x["best_channel"].startswith("Ch7") else "Ch7_PfamPool"] += 1
            if a in fqc_i.index:
                q = fqc_i.loc[a]
                tm_sp = int(q.has_sp) == 1
                rec[f"tmbed_{q.tmbed_loc}"] += 1
                rec["tmbed_has_sp"] += tm_sp
                rec["short_orf"] += "SHORT_ORF" in q.qc_flag
                if sname == "thermo_2135_genes":
                    conf[(th_exp.get(f), tm_sp)] += 1
        row = dict(set=sname, n=len(fams), sequence_found=len(found), mapping=mname, mapped=len(fam_of), **rec,
                   best_channels=";".join(f"{k}:{v}" for k, v in chans.most_common(6)))
        if conf:
            row.update(signalp_exp_tmbed_sp=conf[(True, True)], signalp_exp_tmbed_nosp=conf[(True, False)],
                       signalp_notexp_tmbed_sp=conf[(False, True)], signalp_notexp_tmbed_nosp=conf[(False, False)])
        q4.append(row)
q4 = pd.DataFrame(q4).fillna(0)
q4.to_csv(OUT / "q4_thermoplasmatota.tsv", sep="\t", index=False)
say(q4.to_string(index=False))

# ---------------------------------------------------------------- Q5 habitat direction at function level
say("\n== Q5 habitat direction at function level ==")
ht_ko = {f: str(k).replace("ko:", "").split(",") for f, k in zip(ht.family, ht.ko) if isinstance(k, str) and k.startswith("ko:")}
mk_un = mk[mk["class"] == "match, no function"]
mk_as = mk[mk["class"] == "known function"]
# assigned markers: function terms = paper KO (eggNOG) and GSPA terms of their atlas family (any_primary)
def gspa_terms(f, max_tier):
    h = MAPS["any_primary"].get(f)
    if not h or not h["fam"] or h["fam"] not in fs:
        return set()
    a = h["fam"]
    g = func[(func.fam_id == a) & (func.tier_n <= max_tier) & func.ontology.isin(["KO", "EC3", "EC4", "GO_MF"])]
    return {(o, str(t).replace("ko:", "")) for o, t in zip(g.ontology, g.term)}
as_terms = defaultdict(list)  # (variable, term) -> list of directions of assigned markers
for f, v, dsgn in zip(mk_as.family, mk_as.variable, np.sign(mk_as.screen_t)):
    ts = gspa_terms(f, 4) | {("KO", k) for k in ht_ko.get(f, [])}
    for t in ts:
        as_terms[(v, t)].append(dsgn)
comp = []
for f, v, dsgn in zip(mk_un.family, mk_un.variable, np.sign(mk_un.screen_t)):
    ts = gspa_terms(f, 2)
    hits = [(t, as_terms[(v, t)]) for t in ts if (v, t) in as_terms]
    if hits:
        allv = [x for _, l in hits for x in l]
        comp.append(dict(family=f, variable=v, direction=dsgn, terms=";".join(f"{o}:{t}" for (o, t), _ in hits),
                         n_assigned=len(allv), assigned_mean_sign=float(np.mean(allv)), same=int(np.sign(np.mean(allv)) == dsgn)))
cdf = pd.DataFrame(comp)
cdf.to_csv(OUT / "q5_direction_pairs.tsv", sep="\t", index=False)
n_un_t12 = sum(1 for f in set(mk_un.family) if gspa_terms(f, 2))
say(f"unassigned markers with a Tier 1-2 KO/EC/GO_MF statement (any_primary): {n_un_t12} of {mk_un.family.nunique()}; "
    f"comparable marker-variable rows: {len(cdf)}")
if len(cdf) >= 20:
    from scipy.stats import binomtest
    k = int(cdf.same.sum()); n = len(cdf[cdf.assigned_mean_sign != 0])
    say(f"same direction {k}/{n}; sign test p = {binomtest(k, n, 0.5).pvalue:.3g}")
elif len(cdf):
    say(f"fewer than 20 comparable rows; same direction {int(cdf.same.sum())}/{len(cdf)}; stopped")

# ---------------------------------------------------------------- caution
say("\n== caution ==")
bench = json.load(open(BENCH))
pc = bench.get("tier2_per_channel_unbiased_check_half", {})
rows = []
for o, d in pc.items():
    for ch, w in d.items():
        rows.append(dict(source="check_half_per_channel", ontology=o, channel=ch, n=w.get("n"), mean_pred_p=w.get("mean_pred_p"),
                         observed=w.get("observed_check_acc")))
for o, d in bench.get("tier2_sp_experimental_go_per_channel", {}).items():
    for ch, w in d.items():
        rows.append(dict(source="swissprot_experimental_go_per_channel", ontology=o, channel=ch, n=w.get("n"),
                         mean_pred_p=w.get("mean_pred_p"), observed=w.get("observed_sp_exp_acc")))
pd.DataFrame(rows).to_csv(OUT / "atlas_channel_benchmarks.tsv", sep="\t", index=False)
for sname in ["markers_unassigned", "unassigned_ge20sp", "nb_unassigned_permissive"]:
    for mname in ["EQ_primary", "any_primary"]:
        M = MAPS[mname]
        afs = [M[f]["fam"] for f in SETS[sname] if f in M and M[f]["fam"]]
        st = func[func.fam_id.isin(afs)]
        if len(st):
            say(f"{sname} {mname}: statements {len(st)}; single-pillar {int((st.n_pillars <= 1).sum())}; "
                f"by best_channel {dict(Counter(st.best_channel.map(lambda c: 'Ch7_PfamPool' if c.startswith('Ch7') else c)).most_common(6))}; "
                f"DeepGO-PlusPlus statements by tier {dict(Counter(st.loc[st.best_channel == 'Ch1B_DeepGOPlusPlus', 'tier']))}")
open(OUT / "gspa_analysis_log.txt", "w").write("\n".join(REPORT) + "\n")
