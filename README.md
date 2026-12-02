# Rub’ al-Khali proteome: reproducibility package

The manuscript is `manuscript/sorting_draft.tex`, *Species sorting across a desert sand sea links protein families of unknown function to the physiology of their habitat*. `manuscript/main_v4_sorting_20261202.tex` is the previous version of the same results in a method-first order (`make -C manuscript/sorting_draft paper-previous` builds it). It asks whether habitat preferences of species, measured between adjacent soil compartments at 59 sites of the Rub' al-Khali, identify protein families that follow habitat beyond shared ancestry. Its code, input tables and result tables are in `manuscript/sorting_draft/`; `manuscript/sorting_draft/README.md` maps every result and figure to its script, inputs and command.

## Rebuild the result tables, figures and manuscript

Requirements: Python with the packages of `manuscript/sorting_draft/environment.yml`, `make`, `latexmk` and a TeX distribution.

```bash
conda env create -f manuscript/sorting_draft/environment.yml && conda activate eq-sorting-draft
make            # habitat tests from the six input tables (about 15 minutes on one core), summaries, figures, checks, PDF
make checks     # only recompute the numbers quoted in the manuscript from the result tables (seconds)
make figures    # only redraw the figures from the result tables
make paper      # only typeset the manuscript; fails on undefined references or citations
```

The six input tables of the habitat tests are in `manuscript/sorting_draft/inputs/` (48 MB; origin and checksums in `manuscript/sorting_draft/INPUTS.md`). Steps that need a cluster (site resampling, simulations, the permutation test, read-level comparisons, database searches) are documented targets: `make -C manuscript/sorting_draft cluster` prints their Slurm commands, and their outputs are shipped in `manuscript/sorting_draft/results/`.

## Archived archaeal manuscript

`manuscript/main.tex` and `manuscript/supplementary_notes.tex` (*Widespread desert archaea harbour an export-enriched unknown protein repertoire*) are an earlier manuscript whose Thermoplasmatota results are part of the current one. Its figure generator and tests remain runnable:

```bash
bash reproducibility/reframed_20261108/run_reframed.sh
```

See [`reproducibility/reframed_20261108/README.md`](reproducibility/reframed_20261108/README.md) for its manifest.

## Retain and run historical catalogue verifiers

```bash
IBEX_USER=your_kaust_id bash reproducibility/fetch_large_files.sh
bash reproducibility/run_all.sh
```

Large derived inputs remain on IBEX. The fetch command requires SSH/rsync and authorised project c2014 access, and verifies SHA-256 checksums. The historical harness regenerates historical figures, verifies frozen numerical evidence and builds `manuscript/main.pdf`. For checks requiring only committed compact inputs without historical `main.tex` prose guards, run `python3 reproducibility/darkmatter/check_round7_registered.py` (which checks all 152 H1–H4 claims). Note that in the November 2026 reframing, the general 51.9-million-protein catalogue inventory and benchmark prose were moved from `manuscript/main.tex` to `manuscript/supplementary_notes.tex`; consequently, hardcoded string guards in the historical October scripts (`reproducibility/verify.py`, `reproducibility/darkmatter/current_revision_checks.py`, and `reproducibility/darkmatter/round4_checks.py`) that search `manuscript/main.tex` for October atlas benchmark sentences now correspond to prose in `manuscript/supplementary_notes.tex`.

The visit-matched Thermoplasmatota analysis and historical atlas figures are in
[`reproducibility/darkmatter/natcomms_20261020`](reproducibility/darkmatter/natcomms_20261020), and the November 2026 competitive-mapping integration scripts and tables are in [`reproducibility/integration_20261108`](reproducibility/integration_20261108).

## Contents and scope

- `manuscript/`: the manuscript (`sorting_draft.tex`, `sorting_draft.pdf`), its code, inputs and result tables (`sorting_draft/`), author list (`authors.tex`), bibliography (`references.bib`, `sorting_draft/sorting_refs.bib`) and figures (`figures/sorting/`); the archived archaeal manuscript (`main.tex`, `supplementary_notes.tex`).
- `reproducibility/reframed_20261108/`: Self-contained reframed figure generator, compact inputs, exported per-panel TSVs, SHA-256 manifest, `rep_ko_v2.tsv` provenance, provisional `science-20261108` code snapshot, and active pytest suites.
- `reproducibility/`: Entry points, checksum manifests (`manuscript_snapshot.sha256`), historical claim registry, retained analysis scripts and compact data.
- `code/`, `results/`, `RQ/`: Analysis sources, derived evidence and historical supporting analyses.
- `reviews/`: Review reports, responses and verification evidence.

## Data and repository status

- ENA umbrella study: `PRJEB107792` (children `PRJEB106069`, `PRJEB111735`, `PRJEB125153`; see `notes/ENA_DEPOSIT.md`)
- ENA 16S rRNA V3--V4 amplicon BioProject: `PRJEB106069` (`1,186` deduplicated analytical profiles)
- ENA shotgun metagenome and MAG BioProject: `PRJEB125153` (`ERP204894`; `554` runs across `551` samples; `5,437` MAGs `ERZ29258846`--`ERZ29264282` plus boundary representative `48Dr2__self_SemiBin_25` at `10.0%` contamination under `ERZ29258845`; public release scheduled for `25 November 2026`)
- Released Knowledge Graph v3.0.1 Zenodo archive: `10.5281/zenodo.23134168`
- Bulk MAG/genome Zenodo archive: pending (`[PENDING:BULK-MAG-ZENODO-DOI]`)
- Bulk protein/structure archive (`51,929,855` assembly proteins, `28,159,496` clusters, `106,042` dark-family sequences/alignments/models): pending (`[PENDING:PROTEIN-STRUCTURE-BULK-RELEASE]`)

## Integrated evidence, 10 November 2026

The manuscript incorporates the full microTrait profiles, metabolic-model sensitivity and masking controls, archaeal virus–host candidates, and conserved surface-associated gene pairs. The strongest family-level evidence identifies conserved modules and fold-level hypotheses; no new biochemical function is established. Independent soil proteogenomic data lack adequate coverage to validate the two focal leads. Harmonised external export comparisons remain pending.

Reproduce the new evidence with `reproducibility/mechanism_20261109/run_tests.sh`, `reproducibility/expression_20261110/verify_expression_20261110.py`, and the commands in `reproducibility/integration_20261110/surface_figure/README.md`. Full microTrait matrices, provenance and the ecology sensitivity are maintained in the companion data foundation package. Bulk inputs remain on institutional storage.
