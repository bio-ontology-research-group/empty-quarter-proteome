set -eu
sha256sum -c freeze
hmmalign -h |head -2
gzip -dc ../P031/PF07485.gz >domain.hmm
python3 run.py
