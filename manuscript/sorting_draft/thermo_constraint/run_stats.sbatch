#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=shared
#SBATCH --job-name=thermo_stats
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=%x-%j.out
# On Shaheen III the conda environments are SquashFS images: set ENV_WRAPPER to the mount wrapper there.
[ -z "${ENV_WRAPPER:-}" ] || [ -n "${EQ_ENVS_MOUNTED:-}" ] || exec "$ENV_WRAPPER" bash "$0" "$@"
set -euo pipefail
R=${R:?set R to the work folder (in/, arch/ref/genes.fna, out/)}
PY=${PYTHON:-python3}
cd "$(dirname "$0")"
$PY -c "import sys,numpy,scipy,pandas;print('python',sys.version.split()[0],'numpy',numpy.__version__,'scipy',scipy.__version__,'pandas',pandas.__version__)"
[ -s $R/out/gene_table.tsv.gz ] || $PY 01_gene_table.py --classes $R/in/gene_classes.tsv --fna $R/arch/ref/genes.fna --out $R/out/gene_table.tsv.gz
$PY 03_constraint_stats.py --genes $R/out/gene_table.tsv.gz --positions $R/in/positions.tsv.gz --used $R/in/genes_used.tsv.gz \
   --taxonomy $R/in/taxonomy_r232.tsv --gunc $R/in/gunc_progenomes3.tsv --out $R/out > $R/out/constraint_report.txt
echo STATS_DONE
