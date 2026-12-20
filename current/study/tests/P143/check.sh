set -eo pipefail
export LC_ALL=C
gzip -dc ../P041/bins.gz | awk -F'\t' 'NR==FNR{if(FNR==2)m=$1;next} $8==m||$14~/K06718|K00836|K06720|K10674/{print $1,$2,$3,$4,$5,$6,$8==m?1:0,$14}' ../P040/windows - > coords
python3 verify.py
