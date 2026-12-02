#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=eq-plantsim
#SBATCH --nodes=1
#SBATCH --cpus-per-task=192
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.out
# Planted-association simulations (plant_sim.py): 3 numbers of planted families x 3 shares of phylogenetic variance x
# 20 simulations, 45 in parallel on one node. Writes plant2/<run>/summary.tsv and plant2_summary.tsv in WORK
# (results/planted_simulation_summary.tsv of the paper).
# Environment variables (required):
#   WORK  writable folder containing plant_sim.py and tree_markers.py (from sorting_draft/)
#   IN0   folder with the six test inputs (og_by_species.tsv.gz, q4_species_pref.tsv, genome_traits.tsv,
#         taxonomy_r232.tsv, bac120.tree, ar53.tree)
#   PY    Python 3 with numpy, scipy, pandas, biopython
# Run on Shaheen 23-24 Nov 2026 as:
#   sbatch --export=ALL,WORK=<scratch dir>,IN0=<inputs>,PY=<python> plant.sbatch
set -uo pipefail
: "${WORK:?set WORK}" "${IN0:?set IN0}" "${PY:?set PY}"
B=$WORK; cd $B
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3; mkdir -p plant2 logs in
for f in $IN0/*; do ln -sf $f in/; done; rm -f in/tree_markers.py; cp tree_markers.py in/
IN=$B/in
for N in 30 100 300; do for L in 1.0 0.5 0.0; do for s in $(seq 1 20); do echo "$s $L $N"; done; done; done | xargs -P 45 -n 3 sh -c "$PY plant_sim.py $IN plant2 \$0 \$1 \$2 > logs/plant2_\$0_\$1_\$2.log 2>&1"
head -1 $(ls plant2/*/summary.tsv | head -1) > plant2_summary.tsv; for f in plant2/*/summary.tsv; do tail -n +2 $f; done >> plant2_summary.tsv; wc -l plant2_summary.tsv
