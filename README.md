# Species sorting links neighbouring genes to habitat preferences in desert soils

This repository contains the analysis of protein families in metagenomes from the Rub’ al-Khali. The [current reproducibility package](current/README.md) includes the data and code for the species comparisons, gene neighbourhoods, read shares, functional predictions and Negev RNA analysis.

See the [geographic reanalysis](geography/README.md) and the [dated prediction for new sites](protocol/README.md). The latter is a prospective protocol, with no new outcomes.

## Check the current results

From the repository root, using Python 3.13 on Linux, run

```bash
cd current
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

The public checks start with derived observations and fitted statistics. The [extended checks](current/README.md#extended-checks) also use large inputs on IBEX. The [analysis index](current/study/questions.tsv) records exploratory questions and their outcomes, including negative results. The retrospective comparisons share sites and a genome catalogue.

## Earlier versions

The original manuscript and its build targets remain in this repository for provenance. The [earlier package instructions](docs/previous-package.md) apply to the December 5 snapshot. Paths in those instructions are relative to the repository root. Use the current package above for the revised study.

## Data and repository status

- ENA umbrella study: `PRJEB107792` (children `PRJEB106069`, `PRJEB111735`, `PRJEB125153`; see `notes/ENA_DEPOSIT.md`)
- ENA 16S rRNA V3--V4 amplicon BioProject: `PRJEB106069` (`1,186` deduplicated analytical profiles)
- ENA shotgun metagenome and MAG BioProject: `PRJEB125153` (`ERP204894`; `554` runs across `551` samples; `5,437` MAGs `ERZ29258846`--`ERZ29264282` plus boundary representative `48Dr2__self_SemiBin_25` at `10.0%` contamination under `ERZ29258845`; reads public from `3 December 2026`)
- Released Knowledge Graph v3.1.0 Zenodo archive: `10.5281/zenodo.24823583`
- Bulk MAG/genome Zenodo archive: reserved DOI `10.5281/zenodo.24824084`; public resolution returned HTTP 404 on 5 December 2026, so author publication/verification is pending
- Bulk protein/structure archive (`51,929,855` assembly proteins, `28,159,496` clusters, `106,042` dark-family sequences/alignments/models): pending (`[PENDING:PROTEIN-STRUCTURE-BULK-RELEASE]`)
