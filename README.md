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

## Survey accessions

The shotgun reads and assemblies are in [ENA study PRJEB125153](https://www.ebi.ac.uk/ena/browser/view/PRJEB125153). Use [Supplementary Data 1](current/data/SupplementaryData1.tsv) for the exact genome-to-accession mapping, including the representative 48Dr2__self_SemiBin_25 under ERZ30578563. Earlier versions listed incorrect analysis accessions. The extended archive requires institutional access.
