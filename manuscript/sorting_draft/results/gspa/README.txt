GSPA function atlas v1 (release 2026-11-27) applied to the protein families of the sorting draft (2 December 2026)

What the atlas EQ universe is (from the atlas code and the catalogue README, not assumed)
  - Atlas: /project/k10018/gspa-atlas-v1 on Shaheen III (README.md, FROZEN_SETTINGS.json, GO_MAPPING.md, ML_V3.md).
  - Universe "EQ" = 4,292,446 "MAG-mapped dark representatives" of the unified assembly-level protein catalogue
    (MMseqs2 linclust, 90% identity / 80% coverage: 449,265,306 clusters of 753,305,533 proteins; dark = no UniRef50 hit;
    MAG-mapped = the cluster has a member in a genome bin). Source: empty-quarter-mags/reproducibility/darkmatter/
    upstream_code/04_protein_catalog/darkmatter_clean/README.md ("MAG-mapped dark reps 4,292,446"), and the atlas code
    (ga26_w4_stage1/2: "EQ dark (4,292,446)"). In the atlas, representatives listed in eq_native_identity_crosswalk.tsv.gz
    with an "E" family id were merged into those families, leaving 4,227,363 EQ families. Ids are sample::sample_contig_gene.
  - Sequences: amino-acid column of in/orix_eq_dark_4.29M_3di.tsv.gz inside 10_orix_gpu_raw_dgpp_3di_tmbed.tar (same for
    ATB: in/orix_atb_5.28M_3di.tsv.gz); add5875: out/add5875_fam_reps.faa.gz inside 01_targets_8672_reps.tar.zst.
  - Consequence: the paper's function-unassigned families have a database match and are therefore mostly absent from EQ;
    they reach the atlas through homologous families of the AllTheBacteria (ATB) and GTDB r232 closure (add5875) universes.

Mapping (job 16392851, gspa_map.sbatch; 11 min on one workq node)
  Queries: representatives of the 542,805 paper families present in >= 5 species (og_by_species.tsv.gz), plus the
  Thermoplasmatota ids (981 widespread exported sequence-dark family representatives, 28,671 exported sequence-dark family
  representatives at 30% identity, 2,135 long constrained sequence-dark genes), sequences from orthogroups_all_seqs.fasta
  (571,861 found; 100 of the 981 and 1,322 of the 28,671 representatives are not in the paper's gene calls, because the
  Thermoplasmatota analysis used its own Pyrodigal calls). Targets: 13,075,857 atlas representatives.
  MMseqs2 18.8cc5c: search -s 6 --min-seq-id 0.3 -c 0.7 --cov-mode 0 -e 1e-3 --max-seqs 300.
  Rules applied to the hits (gspa_best_hits.py): primary = identity >= 0.5 and >= 0.8 coverage of both sequences (the
  paper's family definition); loose = 0.3 / 0.7. Per query and universe the best-scoring hit passing the rule is kept;
  "any" = best hit over the three universes.
  Member route (gspa_member_route.py): a paper member bin::sample_contig_gene is translated to sample::sample_contig_gene
  and looked up among the atlas EQ representatives; 1,039,455 paper members carry the id of an atlas EQ representative, but
  only 704,033 (68%) have the identical protein sequence (the genes were called separately on genomes and assemblies); only
  identical pairs are used. The route adds nothing beyond the sequence route for the questions below (16,937 families in
  >= 5 species against 21,759 by sequence; 0 of the 867 habitat markers of the run before the trees were pruned).

  Families matched (q1_coverage.tsv, sets all_families_ge5sp / all_families_ge20sp):
                                  >= 5 species (542,805)   >= 20 species (125,798)
    EQ, primary rule              21,759 (4.0%)            2,001 (1.6%)
    EQ, loose rule                30,516 (5.6%)            3,396 (2.7%)
    ATB, primary                  86,397                   27,972
    add5875, primary              60,038                   21,614
    any universe, primary         142,800 (26.3%)          41,489 (33.0%)
    any universe, loose           495,716 (91.3%)          121,925 (96.9%)
  gspa_mapping_families_ge20sp.tsv.gz: paper family -> atlas family (EQ and any universe, both rules, identity and
  coverages) and the member-route atlas families, for the 125,798 families in >= 20 species.

Analysis (gspa_resolve.py, DuckDB export, gspa_analyse.py via gspa_analyse.sbatch; final job 16393771, rerun as 16393772
with byte-identical result tables; earlier development runs 16393148, 16393275, 16393433, 16393568/9)
  Function statement = Tier 1-4 statement of ontology GO_MF, GO_BP, KO, EC3, EC4, KEGG_PATHWAY, KEGG_MODULE, CURATED_SYSTEM
  or NONENZ_SYSTEM; GO_CC (TMbed) counts as localisation only; MGE_CLASS (geNomad) separately.
  Channel classes (channels_evidence tokens): db = Ch1_* (Pfam2GO, eggNOG, TIGRFAM, HAMAP, SFLD) and Ch8_* (MEROPS, dbCAN,
  AMRFinderPlus); ml = Ch1B_* (CLEAN, DeepGO-PlusPlus, Foldseek active site); context = Ch2_* (SpaceDust homology groups),
  Ch3_MGnify18* (excluded as possibly context-derived), Ch4_ObligateSwap*, Ch5_Unit_*, Ch6_MissingStep_NOGD, Ch7_PfamPool.

Files
  q1_coverage.tsv          per family set x mapping: families mapped, with a function statement, best tier 1-4, novel
                           (is_novel_vs_baseline), every statement db-only (only_ch1), best statement by channel class
                           (bestcls_*), localisation only, MGE class, short-ORF atlas representative
  q1_best_channel.tsv, q1_ontology.tsv   best channel of the best statement; families with a statement per ontology
  q2_neighbour_vs_gspa.tsv neighbour COG category against the category implied by GSPA statements without context channels:
                           n comparable, agreement, Wilson 95% interval, chance agreement (mean and 97.5th percentile of
                           1,000 permutations of the GSPA calls within main phylum x five size classes, seed 20261202),
                           lenient agreement (neighbour category among all categories implied with share >= 0.25), by
                           tier of the GSPA statement; controls on function-assigned test families (vs neighbour, vs true)
  q2_term_to_cog_map.tsv.gz  term -> COG category map: for each GO, KO, EC3, EC4 term, the COG categories of the
                           1,662,515 proteins of eq.emapper.annotations (eggNOG-mapper 2.1.12) that carry the term and a
                           category other than S (multi-letter categories split); main category used if share >= 0.5 and
                           >= 5 proteins. Checked against og_annot: for 251,673 of 272,520 paper families with one COG
                           letter and a KO (92%), the main category of the KO equals the family's category.
  q2_pairs_*.tsv.gz        the compared families with both categories, tier, channel, phylum, size class
  gspa_shortlist_stable_three_test.tsv   shortlist_stable_three_test.tsv with GSPA columns
                                         (made on 2 December for the 154 stable markers of the run before the trees were
                                         pruned; the 155th stable marker, a family with a function, has no row; module
                                         numbers from M95 on are one lower than in ../shortlist/)
  gspa_shortlist_unassigned_40.tex       shortlist_unassigned_40.tex with one added GSPA column
  worked_examples.txt      every atlas statement for the three example families
  q4_thermoplasmatota.tsv  Thermoplasmatota sets: matched, function statements by tier and channel, TMbed classes,
                           TMbed signal peptide against the SignalP-based export label (2,135 genes)
  q5_direction_pairs.tsv   function-unassigned markers with a Tier 1-2 KO/EC/GO_MF statement and function-assigned markers
                           of the same variable sharing the term (17 rows; fewer than 20, so no test)
  atlas_channel_benchmarks.tsv  per-channel check-half accuracy and Swiss-Prot experimental GO accuracy copied from the
                           atlas benchmark_tier1_to_tier4_report.json
  gspa_analysis_log.txt, logs/  printed output of the jobs

Commands (Shaheen III, account k10018; S=/scratch/hohndor/proteome-rev-20261202/gspa, code copied to $S/code)
  sbatch -A k10018 --chdir=$S/map --export=ALL,WITH_SQSH=/project/k10018/sw/sqsh/with-sqsh,GSPA_OUT=$S/map,GSPA_IN=$S/in,\
    PAPER_ORTHO=/project/k10018/empty-quarter/data/catalog/proteins/orthogroups,ATLAS_DIR=/project/k10018/gspa-atlas-v1,\
    GSPA_CODE=$S/code,PYTHON=/project/k10018/sw/envs/gspa-v3/bin/python,MMSEQS=/project/k10018/sw/envs/gspa-tools/bin/mmseqs \
    $S/code/gspa_map.sbatch
  sbatch -A k10018 --chdir=$S/work --export=ALL,WITH_SQSH=/project/k10018/sw/sqsh/with-sqsh,GSPA_MAP=$S/map,GSPA_WORK=$S/work,\
    GSPA_RES=$S/res,GSPA_EXPLORE=$S/explore,GSPA_EMAPPER=/project/k10018/empty-quarter/data/eggnog/eq.emapper.annotations,\
    GSPA_IN=$S/in,GSPA_GO_OBO=/project/k10018/gspa-v3/eq-ref-v1/ref/go.obo,ATLAS_DIR=/project/k10018/gspa-atlas-v1,\
    GSPA_CODE=$S/code,PYTHON=/project/k10018/sw/envs/gspa-v3/bin/python,DUCKDB=/project/k10018/sw/bin/duckdb \
    $S/code/gspa_analyse.sbatch
  $S/in: og_by_species.tsv.gz and thermo id lists (thermo_981_reps.txt = family_rep column of exported_repertoire_20261111/
  families/results/dark_exported_widespread_families_id30_c80.tsv; thermo_dark_exported_reps.txt = class dark_exported of
  localisation/results/family_localisation_exported_families.tsv.gz; thermo_2135_genes.tsv = genome::gene and exported of
  thermo_constraint/missed_homologue_thermoplasmatota_final_selection.tsv with final_selection True).
  $S/res: habitat_marker_candidates, habitat_tests_by_family, neighbour_calls_by_family, shortlist/ (copies of results/).
  $S/explore: og_by_species.tsv.gz, og_annot.tsv.gz, taxonomy_r232.tsv (hypothesis-tests-20261112/fable-pilots/explore6).
  Software: MMseqs2 18.8cc5c (envs/gspa-tools), Python 3 with pandas 2.3.3, numpy 2.5.4, scipy 1.18.1 (envs/gspa-v3),
  DuckDB CLI v1.1.3 (/project/k10018/sw/bin/duckdb). PYTHONHASHSEED=0. Scratch deleted after the run.
