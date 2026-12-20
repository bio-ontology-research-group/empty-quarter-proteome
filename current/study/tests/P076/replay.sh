set -eu
cd "$(dirname "$0")"
(cd ../.. && sha256sum -c tests/P076/freeze)
python3 panel.py | diff - provenance
python3 test.py | diff - result
python3 check.py | diff - verification
