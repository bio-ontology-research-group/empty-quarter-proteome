set -euo pipefail
cd tests/P260
bash select.sh
sha256sum -c freeze inputs.sha256
python3 --version
hmmsearch -h|head -2
python3 pilot.py
python3 score.py |tee results
bash verify.sh |tee verify.log
