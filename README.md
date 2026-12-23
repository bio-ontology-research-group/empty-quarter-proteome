# Do protein families retain their habitat associations across species in desert soils?

This repository contains the analysis of protein families in metagenomes from the Rub’ al-Khali. The [current reproducibility package](current/README.md) includes the data and code for the species comparisons, gene neighbourhoods, read shares, functional predictions and Negev RNA analysis.

The [geographic reanalysis](geography/README.md) contains the original regional predictions. See the [carrier comparisons](current/study/source-data/regions/README.md) for the species and genus exclusions and the [Northwest China comparison](current/study/source-data/external/README.md) for the test in a second desert.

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

## Survey accessions

The shotgun reads and assemblies are in [ENA study PRJEB125153](https://www.ebi.ac.uk/ena/browser/view/PRJEB125153). Use [Supplementary Data 1](current/data/SupplementaryData1.tsv) for the exact genome-to-accession mapping, including the representative 48Dr2__self_SemiBin_25 under ERZ30578563. The extended archive requires institutional access.
