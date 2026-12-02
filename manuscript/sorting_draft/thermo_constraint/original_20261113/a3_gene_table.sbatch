#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=shared
#SBATCH --job-name=eqh_p2_genes
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=%x-%j.out
${MAPPING_ENV:?set MAPPING_ENV to the bin folder of the mapping environment}/python $W/code/a3_gene_table.py $W ${EXT:?set EXT to the external-validation root}
