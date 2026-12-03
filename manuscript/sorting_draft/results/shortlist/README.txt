Shortlist of stable three-test habitat markers and related checks (2 December 2026; tables that depend on the trees rerun on the pruned trees, 3 December 2026).
Scripts are in sorting_draft/ (names beginning with shortlist_); each has its exact command in its docstring.

Definition of the shortlist (shortlist_table.py)
  Rows of ../habitat_marker_candidates.tsv.gz (screen q < 0.05 and tree q < 0.05, same variable and sign) with
  rp_q < 0.05 and sign(rp_t) = sign(screen_t) (robust permutation test) and site_support >= 0.90 (column site_support =
  site_both_<variable> of ../habitat_tests_by_family.tsv.gz: share of 100 site draws in which both the screen and the tree
  test returned the family). Three-test set: 982 rows, 871 families, 174 function-unassigned. Shortlist: 165 rows,
  155 families, 40 function-unassigned (class 'match, no function'; 45 rows).
  Variables: RS root-adjacent vs surface, RD root-adjacent vs subsurface, DS subsurface vs surface, km transect position;
  direction + = carriers more frequent in root-adjacent (RS, RD), subsurface (DS) or towards the east (km).

shortlist_stable_three_test.tsv   one row per family and variable: habitat and direction in words; screen t and q,
                                  within-genus t, tree t and q, robust permutation t and q; site and block support;
                                  t and q on genomes passing the chimerism screen (pass_t, pass_q, pass_keeps);
                                  carriers (species, genera, families, phyla, main phylum and share); occurrences (gene
                                  copies in the loci table); annotation class in the analysis and in the public release;
                                  eggNOG description, Bakta product of the representative, Pfam, COG, KEGG; neighbour
                                  call (COG letter, weight f, agreement; rule strict f>=2 & share>=0.9, permissive f>=1 &
                                  share>=0.7); conserved neighbours at -2..+2 (share >= 20%); three strongest conserved
                                  neighbours (genera with both families within three genes / genera of the family);
                                  cooc_group: families of the shortlist with carrier-set Jaccard >= 0.3, single linkage
                                  (133 groups for 155 families; 38 groups for the 40 unassigned families)
shortlist_counts.txt              the counts above
shortlist_context_by_position.tsv most frequent Pfam architecture at positions -5..+5 around each shortlist family
                                  (oriented by the focal strand), share of occurrences, same-strand share
shortlist_unassigned_context_positions.tsv, shortlist_unassigned_context_joint.tsv
                                  the same for the 40 unassigned families, with the phyla in which each neighbour occurs,
                                  and the joint arrangement (all positions -3..+3 with share >= 0.3 present together)
                                  (shortlist_context.py, input shortlist_loci_genes.tsv.gz from shortlist_loci.py)
shortlist_reps_domains.tsv.gz     Pfam-A and TIGRFAM 15.0 domains of the representatives of the shortlist, of the 522
                                  trace-gas neighbour families and of the 40 unassigned families (shortlist_hmmscan.py)
shortlist_unassigned_literature.tsv  the 40 unassigned families: current domain, literature class (i function proposed in
                                  the literature, with reference; ii domain known, no functional study; iii no domain)
shortlist_unassigned_40.tex       supplementary table of the 45 unassigned rows (shortlist_tex.py)

Hydrogenase groups (shortlist_hydrogenase_groups.py, shortlist_tracegas_groups.py)
  Typing of the ecology paper (atmo_classification_v2.tsv: every K06281 large subunit of the 5,438 representatives
  typed by best DIAMOND hit in HydDB; CoxL by active-site motif) joined to the families through genome + locus tag.
hydrogenase_typed_genes.tsv.gz    6,432 typed genes and their family (5,168 matched; 788 of 1,111 group-1l genes)
hydrogenase_family_groups.tsv     typed genes per family and class; every large-subunit family is a single class
hydrogenase_neighbour_groups.tsv.gz  genera in which a family lies within 3 or 5 genes of a typed gene, per class
tracegas_q3a_groups.tsv           the 522 trace-gas neighbour families of the manuscript with the class of their partner
                                  and the share of genera within 3 genes of a typed 1l, 1h, 2a or form-I CoxL gene
tracegas_group1l_neighbours.tsv   unassigned families within 3 genes of a group-1l large subunit in >= 30% (and >= 5)
                                  of their genera (24 families), with habitat statistics
tracegas_markers_groups.tsv       hydrogenase-annotated habitat marker families with their group context

levy_enrichment.tsv               root-adjacent markers against the reproducible plant-associated Pfam domains of Levy et
                                  al. 2018 (Supplementary Data 41588_2017_12_MOESM13_ESM.xlsx, sheet a), against 10,000
                                  random sets matched on carrier-number deciles (shortlist_levy.py, seed 20261202)
shortlist_loci_genes.tsv.gz       every gene within five positions of every occurrence of the 154 shortlist families of 2 December (the
                                  155th, a family with a function added by the rerun on the pruned trees, is not included)
                                  (shortlist_loci.py; 18 columns with a complete header; 19.6 MB)
fitness_summary.txt               function-unassigned families with a neighbour call that have a homologue among the
                                  Fitness Browser proteins (DIAMOND blastp --sensitive, E <= 1e-5, identity >= 30%,
                                  query coverage >= 70%; aaseqs and feba.db of 27 Oct 2026) and whose best homologue has
                                  >= 1 specific phenotype (table SpecificPhenotype)
fitness_best_hits.tsv.gz          per family: best homologue, identity, specific phenotypes, neighbour call
fitness_agreement.tsv             neighbour category against the kind of condition of the specific phenotypes, permissive
                                  and strict rule, with expectation from the margins, Fisher test and bootstrap interval
                                  (shortlist_fitness_agreement.py)
fitness_focus.tsv.gz              DUF4212, DUF2271, the three proposed new examples and YCII: specific phenotypes and the
                                  ten strongest fitness values of each homologue (shortlist_fitness.py)
