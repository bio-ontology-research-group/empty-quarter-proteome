set -eu
sha256sum -c tests/P262/{freeze,inputs.sha256}
python3 tests/P262/count.py
