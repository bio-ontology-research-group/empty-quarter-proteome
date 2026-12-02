#!/bin/bash
#SBATCH --job-name=gspa-map
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=14:00:00
#SBATCH --output=%x-%j.log
# Map the paper's protein families to the GSPA atlas v1 (release 2026-11-27) through sequences.
#
# Environment (all required):
#   GSPA_OUT        output folder on /scratch
#   GSPA_IN         folder with og_by_species.tsv.gz and the extra id lists (thermo_*.txt / .tsv)
#   PAPER_ORTHO     folder with orthogroups_cluster.tsv and orthogroups_all_seqs.fasta
#   ATLAS_DIR       the atlas folder (gspa-atlas-v1)
#   GSPA_CODE       folder with gspa_*.py
#   PYTHON, MMSEQS  executables (Python 3 with numpy/pandas; MMseqs2 18.8cc5c)
# Submitted as:
#   sbatch -A k10018 --chdir=$GSPA_OUT --export=ALL,GSPA_OUT=...,GSPA_IN=...,PAPER_ORTHO=...,ATLAS_DIR=...,GSPA_CODE=...,PYTHON=...,MMSEQS=... gspa_map.sbatch
# Software images on Shaheen are SquashFS images: the job re-executes itself inside with-sqsh when WITH_SQSH is set.
[ -n "$EQ_ENVS_MOUNTED" ] || [ -z "$WITH_SQSH" ] || exec "$WITH_SQSH" bash "$0" "$@"
set -euo pipefail
T=${SLURM_CPUS_ON_NODE:-32}; [ "$T" -gt 192 ] && T=192
cd "$GSPA_OUT"; mkdir -p tgt db tmp
date; echo "threads $T"; "$MMSEQS" version

# 1. queries
"$PYTHON" "$GSPA_CODE/gspa_prepare_queries.py" "$GSPA_IN/og_by_species.tsv.gz" "$PAPER_ORTHO/orthogroups_all_seqs.fasta" q 5 \
  "$GSPA_IN/thermo_981_reps.txt" "$GSPA_IN/thermo_dark_exported_reps.txt" "$GSPA_IN/thermo_2135_genes.tsv"

# 2. targets: EQ and ATB representatives from the raw GPU archive (amino-acid column of the 3Di tables),
#    add5875 representatives and the EQ identity crosswalk from archive 01
if [ ! -s tgt/targets.faa ]; then
  tar -xOf "$ATLAS_DIR/10_orix_gpu_raw_dgpp_3di_tmbed.tar" in/orix_eq_dark_4.29M_3di.tsv.gz | zcat | awk -F'\t' 'NR>1{print ">"$1"\n"$2}' > tgt/eq_targets.faa
  tar -xOf "$ATLAS_DIR/10_orix_gpu_raw_dgpp_3di_tmbed.tar" in/orix_atb_5.28M_3di.tsv.gz | zcat | awk -F'\t' 'NR>1{print ">ATB|"$1"\n"$2}' > tgt/atb_targets.faa
  zstd -dc "$ATLAS_DIR/01_targets_8672_reps.tar.zst" | tar -xf - -C tgt out/add5875_fam_reps.faa.gz in/ref_and_benchmarks/eq_native_identity_crosswalk.tsv.gz
  { sed 's/^>/>EQ|/' tgt/eq_targets.faa; cat tgt/atb_targets.faa; zcat tgt/out/add5875_fam_reps.faa.gz | sed 's/^>\([^ ]*\).*/>ADD|\1/'; } > tgt/targets.faa
  rm -f tgt/atb_targets.faa
fi
grep -c '^>' tgt/targets.faa tgt/eq_targets.faa q/queries.faa

# 3. search: MMseqs2, sensitivity 6, at least 30% identity and 70% coverage of both sequences (looser rule);
#    the primary rule (50% identity, 80% coverage of both) is applied to the same hits by gspa_best_hits.py
"$MMSEQS" createdb q/queries.faa db/q >/dev/null
"$MMSEQS" createdb tgt/targets.faa db/t >/dev/null
"$MMSEQS" search db/q db/t db/res tmp --threads "$T" -s 6 --min-seq-id 0.3 -c 0.7 --cov-mode 0 -e 1e-3 --max-seqs 300 --split-memory-limit 300G >search.log 2>&1
"$MMSEQS" convertalis db/q db/t db/res hits.m8 --threads "$T" \
  --format-output query,target,fident,alnlen,qlen,tlen,qstart,qend,tstart,tend,evalue,bits >/dev/null
gzip -f hits.m8
"$PYTHON" "$GSPA_CODE/gspa_best_hits.py" hits.m8.gz best_hits.tsv.gz

# 4. member-level route
"$PYTHON" "$GSPA_CODE/gspa_member_route.py" "$PAPER_ORTHO/orthogroups_cluster.tsv" "$PAPER_ORTHO/orthogroups_all_seqs.fasta" tgt/eq_targets.faa member_route.tsv.gz
rm -rf tmp db/res*
date
