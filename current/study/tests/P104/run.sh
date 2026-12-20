set -eo pipefail
gzip -dc ../P041/bins.gz | LC_ALL=C awk -F'\t' '$14=="ko:K00928"' > ask
python3 census.py
python3 score.py
