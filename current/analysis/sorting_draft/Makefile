# Rebuild of the analyses, figures and checks of sorting_draft.tex.
#
#   make checks                       recompute quoted numbers from results/ and check every table (seconds)
#   make figures                      redraw the figures from results/ (seconds); species and unknown figures also
#                                     need FIG_INPUT, the repertoire figure REPRO_ROOT
#   make tests INPUT=<dir>            screen and tree test from the six input files into $(RESULTS)/tests (~15 min)
#   make summaries INPUT=<dir>        small summary tables (lineage replication, site intervals, overview tables)
#   make paper                        typeset ../sorting_draft.tex and fail on undefined references or citations
#   make all INPUT=<dir>              tests, summaries, figures, checks, paper
#   make cluster                      print the Slurm commands of the cluster-scale steps (nothing is run)
#
# INPUT holds the six inputs of the habitat tests: og_by_species.tsv.gz, q4_species_pref.tsv, genome_traits.tsv,
# taxonomy_r232.tsv, bac120.tree, ar53.tree (INPUTS.md lists their origin and checksums).
INPUT      ?= inputs
RESULTS    ?= results
FIGDIR     ?= ../figures/sorting
PYTHON     ?= python3
# extra inputs of the overview tables and of two figures (INPUTS.md); default: the INPUT folder
OVERVIEW_INPUT ?= $(INPUT)
FIG_INPUT  ?= $(INPUT)
# exported-repertoire result tables (public package, reproducibility/); the repertoire figure is skipped if unset
REPRO_ROOT ?= ../../reproducibility
PAPER_OUT  ?= review-build
PAPER      ?= sorting_draft

.PHONY: all analyses publication-tables tests summaries figures checks paper cluster siteboot nulls planted permutation mapping atlas environmental fitness external companion clean-paper verify-tests
.DEFAULT_GOAL := all
.NOTPARALLEL:
.PHONY: revision-inputs revision-analyses revision-checks
all: figures publication-tables checks paper

figures:
	cd .. && $(PYTHON) revision/dark.py
	$(PYTHON) make_overview_figure.py $(RESULTS)/overview $(FIGDIR)
	cd .. && $(PYTHON) revision/marker_figure.py
	cd .. && $(PYTHON) revision/annotations/publish.py
	cp ../revision/annotations/fig_sorting_unknown.pdf $(FIGDIR)/

publication-tables:
	cd .. && $(PYTHON) revision/mask/summary.py
	cd .. && $(PYTHON) revision/shared/recount.py
	cd .. && $(PYTHON) revision/shared/publish.py
	cd .. && $(PYTHON) revision/null/summary.py
	cd .. && $(PYTHON) revision/biology/rebuild_biology.py
	cd .. && $(PYTHON) revision/context/build_context.py
	cd .. && $(PYTHON) revision/final_checks.py
	cd .. && $(PYTHON) revision/annotations/publish.py
	cd .. && $(PYTHON) revision/publish.py

revision-inputs:
	cd .. && sha256sum --quiet -c revision/inputs.sha256

revision-analyses: revision-inputs
	cd .. && bash revision/rebuild.sh
	$(MAKE) all

revision-checks:
	cd .. && $(PYTHON) revision/flags/closing.py
	cd .. && $(PYTHON) revision/flags/recount.py
	cd .. && python3 revision/rank/audit.py
	cd .. && python3 revision/companion/check.py
	cd .. && $(PYTHON) revision/transfer/check.py
	cd .. && $(PYTHON) revision/shared/check_pairs.py
	cd .. && $(PYTHON) revision/resampling/summary.py
	cd .. && $(PYTHON) revision/integration.py
	cd .. && $(PYTHON) revision/products/verify.py
	cd .. && $(PYTHON) revision/check.py
	cd .. && $(PYTHON) revision/verify_publication.py

archived-all: archived-analyses
	$(MAKE) paper

analyses: revision-analyses

archived-analyses: quick-tests tests
	$(MAKE) summaries
	$(MAKE) verify-tests
	$(MAKE) figures
	$(MAKE) supporting-analyses
	$(MAKE) batch-summary
	$(MAKE) effects
	$(MAKE) publication-tables
	$(MAKE) checks
	$(PYTHON) final_review_audit.py $(RESULTS)

# ---------------------------------------------------------------- habitat tests (Slurm compute node)
tests: $(RESULTS)/tests/screen.tsv.gz $(RESULTS)/tests/tree.tsv.gz $(RESULTS)/screen_splits.log
$(RESULTS)/tests/screen.tsv.gz: habitat_markers.py $(wildcard $(INPUT)/*)
	mkdir -p $(RESULTS)/tests
	$(PYTHON) habitat_markers.py $(INPUT) $(RESULTS)/tests/screen --cov completeness,contamination,size --cov-both --perm 100 --splits 30 \
	  > $(RESULTS)/tests/screen.log
$(RESULTS)/tests/tree.tsv.gz: $(RESULTS)/tests/screen.tsv.gz tree_markers.py
	$(PYTHON) tree_markers.py $(INPUT) $(INPUT)/bac120.tree $(INPUT)/ar53.tree $(RESULTS)/tests/screen.tsv.gz $(RESULTS)/tests/tree \
	  > $(RESULTS)/tests/tree.log
# replication of direction across halves of the taxonomic families (Fig. 3c): 30 random divisions, seed 7
$(RESULTS)/screen_splits.log: $(RESULTS)/tests/screen.tsv.gz
	cp $(RESULTS)/tests/screen.log $@

# ---------------------------------------------------------------- summaries
summaries: $(RESULTS)/composition_by_class.tsv $(RESULTS)/site_resample_intervals.tsv $(RESULTS)/overview/sites.tsv $(RESULTS)/loci_figure_occurrences.tsv.gz
$(RESULTS)/site_resample_intervals.tsv $(RESULTS)/lineage_replication.tsv: $(RESULTS)/site_resample_summary.txt $(RESULTS)/screen_splits.log marker_summaries.py
	$(PYTHON) marker_summaries.py $(RESULTS)/site_resample_summary.txt $(RESULTS)/screen_splits.log $(RESULTS)
$(RESULTS)/overview/sites.tsv: overview_tables.py $(INPUT)/design.tsv $(INPUT)/site_coordinates.tsv $(INPUT)/og_annot.tsv.gz $(INPUT)/catalogue_counts.tsv
	mkdir -p $(RESULTS)/overview
	$(PYTHON) overview_tables.py $(OVERVIEW_INPUT)/design.tsv $(OVERVIEW_INPUT)/site_coordinates.tsv $(OVERVIEW_INPUT)/og_by_species.tsv.gz \
	  $(OVERVIEW_INPUT)/og_annot.tsv.gz $(INPUT)/catalogue_counts.tsv $(RESULTS)/overview
# example loci with release locus tags (needs the gene-level crosswalk rows of the example contigs: CROSSWALK=<file>)
loci:
	$(PYTHON) loci_examples.py $(RESULTS)/loci_three_families_genes.tsv.gz $(INPUT)/taxonomy_r232.tsv $(RESULTS)/loci $(CROSSWALK) > $(RESULTS)/loci_examples.log
# families of the loci figure (results/loci_figure_families.tsv): occurrences, example loci with release locus tags
# (crosswalk rows of the example genes are shipped in results/) and the LaTeX body of the supplementary loci table
LOCI_GENES = $(RESULTS)/loci_three_families_genes.tsv.gz,$(RESULTS)/shortlist/shortlist_loci_genes.tsv.gz
$(RESULTS)/loci_figure_occurrences.tsv.gz: $(RESULTS)/loci_figure_families.tsv loci_examples.py loci_table_tex.py
	$(PYTHON) loci_examples.py $(LOCI_GENES) $(INPUT)/taxonomy_r232.tsv $(RESULTS)/loci_figure $(RESULTS)/loci_figure_crosswalk_rows.tsv.gz \
	  --families $(RESULTS)/loci_figure_families.tsv > $(RESULTS)/loci_figure_examples.log
	$(PYTHON) loci_table_tex.py $(RESULTS)/loci_figure_examples.tsv $(RESULTS)/loci_examples_table.tex $(RESULTS)/loci_examples_shortlist.tsv > /dev/null

# ---------------------------------------------------------------- figures
archived-figures:
	mkdir -p $(FIGDIR)
	$(PYTHON) make_overview_figure.py $(RESULTS)/overview $(FIGDIR)
	$(PYTHON) make_marker_figure.py $(RESULTS) $(FIGDIR) > /dev/null
	$(PYTHON) make_loci_figure.py $(LOCI_GENES) $(RESULTS)/loci_figure_occurrences.tsv.gz $(RESULTS)/loci_figure_families.tsv $(RESULTS)/loci_figure_names.tsv $(FIGDIR) $(RESULTS) > /dev/null
	$(PYTHON) make_figures.py $(FIG_INPUT) $(RESULTS) $(FIGDIR)
	$(PYTHON) make_repertoire_figure.py $(REPRO_ROOT) $(FIGDIR)
	$(PYTHON) $(REPRO_ROOT)/reframed_20261108/plot_proteome_reframed.py --out $(FIGDIR)/.. --panel-dir $(RESULTS)/credibility_panels --comp-res $(REPRO_ROOT)/reframed_20261108/inputs/compute_results --repro-dm $(REPRO_ROOT)/darkmatter --arch-res $(REPRO_ROOT)/integration_20261108/results --only-credibility

# ---------------------------------------------------------------- checks
verify-tests: tests
	$(PYTHON) verify_tests.py $(RESULTS)/habitat_tests_by_family.tsv.gz $(RESULTS)/tests/screen.tsv.gz $(RESULTS)/tests/tree.tsv.gz

checks: revision-checks
	$(PYTHON) checks.py $(RESULTS) expected_numbers.tsv
	$(PYTHON) validate_publication.py $(RESULTS)

effects:
	$(PYTHON) effect_sizes.py $(INPUT) $(RESULTS)/habitat_marker_candidates.tsv.gz $(RESULTS)/marker_biology/marker_function_groups.tsv $(RESULTS)/effects

archived-publication-tables:
	$(PYTHON) publish_tables.py $(RESULTS) > $(RESULTS)/publication_tables.log
	$(PYTHON) publish_remaining_tables.py $(RESULTS)
	$(PYTHON) manuscript_numbers.py $(RESULTS)

# ---------------------------------------------------------------- manuscript
paper:
	cd .. && $(PYTHON) revision/order/current.py
	mkdir -p $(PAPER_OUT)
	cd $(PAPER_OUT) && [ -f $(PAPER).bbl ] || : > $(PAPER).bbl && TEXINPUTS=.:$(abspath ..): BIBINPUTS=.:$(abspath ..): latexmk -pdf -bibtex -e '$$bibtex_use=2' -interaction=nonstopmode -halt-on-error $(abspath ..)/$(PAPER).tex > $(abspath $(PAPER_OUT))/latexmk.out 2>&1 \
	  || { tail -30 $(abspath $(PAPER_OUT))/latexmk.out; exit 1; }
	@if grep -E "(Reference|Citation).*undefined|There were undefined" $(PAPER_OUT)/$(PAPER).log; then \
	  echo "undefined references or citations"; exit 1; else echo "paper: $(PAPER_OUT)/$(PAPER).pdf, no undefined references or citations"; fi
	@if [ "$(PAPER_OUT)" != paper-build ]; then mkdir -p paper-build && cp $(PAPER_OUT)/$(PAPER).pdf paper-build/; fi
	@if [ "$(PAPER)" = sorting_draft ]; then $(MAKE) paper PAPER=supplementary; fi
# the version before the rewrite along the storyline "what the desert selects for"
paper-previous:
	$(MAKE) paper PAPER=main_v4_sorting_20261202
clean-paper:
	rm -rf $(PAPER_OUT)

# ---------------------------------------------------------------- cluster-scale steps (printed, not run)
cluster: siteboot nulls planted permutation mapping atlas environmental fitness external companion
siteboot:
	@echo "# resampling of sites, 209 draws, one workq node, about 6 h (Shaheen III)"
	@echo "sbatch --account=<account> --export=ALL,WORK=<scratch dir with in/>,PY=<python>,CODE=$(CURDIR) site_resample.sbatch"
	@echo "# then: cp <WORK>/site_resample_summary.txt $(RESULTS)/ && make summaries"
nulls:
	@echo "# null simulations: 30 per share of phylogenetic variance (0, 0.5, 0.9, 0.95, 1), each about 15 min on one core"
	@echo "for L in 0.0 0.5 0.9 0.95 1.0; do for s in \$$(seq 1 30); do echo \$$s \$$L; done; done | xargs -P 45 -n 2 sh -c '$(PYTHON) null_sim.py <IN> <OUT> \$$0 \$$1'"
	@echo "# run inside one sbatch job (workq node); IN holds the six inputs plus habitat_markers.py and tree_markers.py"
planted:
	@echo "sbatch --account=<account> --export=ALL,WORK=<scratch dir with plant_sim.py and tree_markers.py>,IN0=<six inputs>,PY=<python> plant.sbatch"
permutation:
	@echo "# robust permutation test on the observed preferences (1,000 null phenotypes, early stopping), one workq node"
	@echo "sbatch --account=<account> -p workq -N1 -t 24:00:00 --wrap '$(PYTHON) robust_permutration.py <IN> rp_real --workers 180'  # default seed"
	@echo "# benchmark on planted simulations: rp_plant_sim.py IN SE_TSV OUT SIM LAMBDA NPLANT WORKERS, then rp_sim_summary.py"
mapping:
	@echo "# within-species comparisons from read mapping (inStrain profiles): power_inject.py VIEW CODE OUT NPROC and"
	@echo "# power_alleles.py VIEW CODE OUT NPROC, one workq node each; inputs are the per-sample inStrain outputs of the data paper"
atlas:
	@echo "# comparison with the GSPA function atlas v1: sequence search of the family representatives against the atlas"
	@echo "# representatives, then the analysis; both read their paths from environment variables (see the two files)"
	@echo "sbatch --account=<account> gspa_map.sbatch && sbatch --account=<account> gspa_analyse.sbatch   # tables in $(RESULTS)/gspa"
environmental:
	@echo "# measured soil pH, field temperature, climate collinearity and proteome trait PIC tests (Shaheen III)"
	@echo "sbatch --account=<account> environmental_axes/environment_full.sbatch   # tables in $(RESULTS)/environment"
fitness:
	@echo "# condition-specific Fitness Browser leave-one-species-out ablation (requires feba.db.gz on cluster)"
	@echo "sbatch --account=<account> -p workq -N1 -t 02:00:00 --wrap '$(PYTHON) fitness_ablation/fitness.py'   # tables in $(RESULTS)/fitness_ablation"
external:
	@echo "# NW China pairing audit and Qaidam Basin recovery-source comparison (requires staged external MAGs)"
	@echo "sbatch --account=<account> external_deserts/external_secondary.sbatch   # tables in $(RESULTS)/external_deserts"
companion:
	@echo "# 90-case conditional phylogenetic grouping benchmark, Fitch transitions and genome-wide gene proximity"
	@echo "sbatch --account=<account> --array=0-2 companion_benchmark/benchmark_full.sbatch   # tables in $(RESULTS)/companion_benchmark"

.PHONY: quick-tests composition clean
quick-tests:
	$(PYTHON) -m unittest -v test_revision.py
$(RESULTS)/composition_by_class.tsv: composition_summary.py $(INPUT)/og_composition.tsv.gz $(INPUT)/og_annot.tsv.gz
	$(PYTHON) composition_summary.py $(INPUT) $@
composition:
	mkdir -p $(RESULTS)/composition
	$(PYTHON) hydrophilic_by_source.py $(INPUT)/composition_by_genome.tsv $(INPUT)/excluded_genomes.txt > $(RESULTS)/composition/by_source.txt
	$(PYTHON) hydrophilic_within_lineage.py $(INPUT)/composition_by_genome.tsv $(INPUT)/excluded_genomes.txt > $(RESULTS)/composition/within_lineage.txt
# Delete only products whose complete recipes are available from the shipped inputs.
clean: clean-paper
	rm -rf $(RESULTS)/tests
	rm -f $(RESULTS)/overview/sites.tsv $(RESULTS)/overview/compartments.tsv $(RESULTS)/overview/family_classes.tsv
	rm -f $(RESULTS)/composition_by_class.tsv $(RESULTS)/site_resample_intervals.tsv $(RESULTS)/lineage_replication.tsv $(RESULTS)/screen_splits.log $(RESULTS)/loci_figure_occurrences.tsv.gz

.PHONY: supporting-analyses
supporting-analyses: composition
	mkdir -p $(RESULTS)/repair $(RESULTS)/mutation
	$(PYTHON) repair_rebuild.py $(INPUT)/repair_genome_counts.tsv $(RESULTS)/repair
	$(PYTHON) population_summary.py $(INPUT)/population_gene_power.tsv $(RESULTS)
	$(PYTHON) allele_summary.py $(INPUT) $(RESULTS)
	$(PYTHON) mutation_summary.py $(INPUT) $(RESULTS)/mutation
	$(PYTHON) spectrum_by_compartment.py $(INPUT)/mutation_spectrum.tsv.gz > $(RESULTS)/mutation/six_classes.txt

.PHONY: effects batch-summary
batch-summary:
	$(PYTHON) batch_checks.py $(INPUT) $(INPUT)/library_batches.tsv $(RESULTS)/batch > $(RESULTS)/batch_rebuild.log
	cp $(RESULTS)/batch/preferences_batch.tsv $(RESULTS)/batch_preferences_batch.tsv
	cp $(RESULTS)/batch/pairs_bray_curtis_summary.tsv $(RESULTS)/batch_pairs_bray_curtis_summary.tsv
	cp $(RESULTS)/batch/variance_visit_batch.tsv $(RESULTS)/batch_variance_visit_batch.tsv
	$(PYTHON) sens_prefs.py $(INPUT) $(RESULTS)/batch/test-input --batches $(INPUT)/library_batches.tsv --within-batch > $(RESULTS)/batch/preferences.log
	$(PYTHON) habitat_markers.py $(RESULTS)/batch/test-input $(RESULTS)/batch/screen --cov completeness,contamination,size --cov-both --perm 0 --splits 0 > $(RESULTS)/batch/screen.log
	$(PYTHON) tree_markers.py $(RESULTS)/batch/test-input $(INPUT)/bac120.tree $(INPUT)/ar53.tree $(RESULTS)/batch/screen.tsv.gz $(RESULTS)/batch/tree > $(RESULTS)/batch/tree.log
	$(PYTHON) batch_marker_overlap.py $(RESULTS)/habitat_tests_by_family.tsv.gz $(RESULTS)/batch/screen.tsv.gz $(RESULTS)/batch/tree.tsv.gz $(RESULTS)/batch_marker_overlap.tsv
	$(PYTHON) second_pass_summary.py $(INPUT) $(RESULTS)
