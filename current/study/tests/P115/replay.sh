set -eu
sha256sum -c tests/P115/freeze
cd tests/P115
sha256sum -c inputs.sha256
hmmsearch -h | head -3
python3 count.py > result.log
bash check.sh > check.log
python3 review/audit.py > review/audit.log
