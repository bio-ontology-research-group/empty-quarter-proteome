#!/bin/bash
#SBATCH --job-name=gspa-analyse
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.log
# Resolve the mapped atlas families, export their atlas rows with DuckDB and answer questions 1-5.
#
# Environment (all required):
#   GSPA_MAP   output folder of gspa_map.sbatch
#   GSPA_WORK  output folder of this job (on /scratch)
#   GSPA_RES   the paper's results folder (sorting_draft/results, copied to /scratch)
#   GSPA_EXPLORE folder with og_by_species.tsv.gz, taxonomy_r232.tsv, og_annot.tsv.gz
#   GSPA_EMAPPER eggNOG-mapper annotations (eq.emapper.annotations)
#   GSPA_IN    folder with thermo_2135_genes.tsv
#   ATLAS_DIR  the atlas folder (gspa-atlas-v1); GSPA_CODE folder with gspa_*.py
#   GSPA_GO_OBO (optional) go.obo for GO term names
#   PYTHON, DUCKDB executables (DuckDB CLI as shipped in /project/k10018/sw/bin/duckdb)
# Submitted as:
#   sbatch -A k10018 --chdir=$GSPA_WORK --export=ALL,GSPA_MAP=...,GSPA_WORK=...,... gspa_analyse.sbatch
[ -n "$EQ_ENVS_MOUNTED" ] || [ -z "$WITH_SQSH" ] || exec "$WITH_SQSH" bash "$0" "$@"
set -euo pipefail
export PYTHONHASHSEED=0   # fixed set order, so that row order of the outputs is reproducible
mkdir -p "$GSPA_WORK/out" "$GSPA_WORK/duckdb_tmp"; cd "$GSPA_WORK"
date; "$DUCKDB" --version
"$PYTHON" "$GSPA_CODE/gspa_resolve.py" "$GSPA_MAP" "$GSPA_WORK"
cd "$ATLAS_DIR"
"$DUCKDB" -readonly gspa_atlas_v1.duckdb <<SQL
SET threads=64; SET memory_limit='200GB'; SET temp_directory='$GSPA_WORK/duckdb_tmp';
CREATE TEMP TABLE r AS SELECT * FROM read_csv('$GSPA_WORK/atlas_reps.tsv', delim='\t', header=true, all_varchar=true);
CREATE TEMP TABLE fq AS
  SELECT q.* FROM family_qc q WHERE q.fam_id IN (SELECT fam_guess FROM r WHERE fam_guess <> '')
  UNION
  SELECT q.* FROM family_qc q WHERE q.universe = 'ATB' AND q.rep_id IN (SELECT rep_id FROM r WHERE universe = 'ATB');
COPY fq TO '$GSPA_WORK/fqc.tsv.gz' (HEADER, DELIMITER '\t', COMPRESSION gzip);
COPY (SELECT a.* FROM annotations a WHERE a.fam_id IN (SELECT fam_id FROM fq))
  TO '$GSPA_WORK/ann.tsv.gz' (HEADER, DELIMITER '\t', COMPRESSION gzip);
COPY (SELECT DISTINCT ontology, term, go_term, go_name FROM read_parquet('annotations_go_mapped.parquet')
      WHERE go_mapping_level IN ('native', 'exact') AND fam_id IN (SELECT fam_id FROM fq))
  TO '$GSPA_WORK/names.tsv.gz' (HEADER, DELIMITER '\t', COMPRESSION gzip);
SELECT universe, count(*) AS families FROM fq GROUP BY 1;
SQL
cd "$GSPA_WORK"
"$PYTHON" "$GSPA_CODE/gspa_analyse.py" "$GSPA_WORK" "$GSPA_MAP" "$GSPA_RES" "$GSPA_EXPLORE" "$GSPA_EMAPPER" "$GSPA_IN" \
  "$ATLAS_DIR/benchmark_tier1_to_tier4_report.json" "$GSPA_WORK/out" ${GSPA_GO_OBO:-}
rm -rf duckdb_tmp
date
