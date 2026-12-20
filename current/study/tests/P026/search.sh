set -eo pipefail
sha256sum -c manifest
zcat panel.gz | hmmsearch --cpu 4 --cut_ga --domtblout dom model - >search.log
python3 audit.py >results
cat results
