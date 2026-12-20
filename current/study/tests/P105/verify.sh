set -eo pipefail
export LC_ALL=C OPENBLAS_NUM_THREADS=1
gzip -dc ../P041/bins.gz | awk -F'\t' '{g=$1;n[g]++;k[g]+=($14~/ko:/);a[g]+=($14~/(^|,)ko:K06718(,|$)/);b[g]+=($14~/(^|,)ko:K00836(,|$)/);c[g]+=($8=="V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2" && $14~/(^|,)ko:K06720(,|$)/)} END{for(g in n)print g,a[g],b[g],c[g],n[g],k[g]}' OFS='\t' |sort |diff - <(tail -n+2 bins.tsv|sort)
sed -n '/^```python/,/^```$/p' review.md|sed '1d;$d'|python3
