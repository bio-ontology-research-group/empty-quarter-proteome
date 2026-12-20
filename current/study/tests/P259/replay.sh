set -euo pipefail
sha256sum -c tests/P259/freeze
cd tests/P259
sha256sum -c inputs.sha256
python3 census.py | tee result.log
python3 gate.py | tee gate.log
bash verify.sh | tee verify.log
