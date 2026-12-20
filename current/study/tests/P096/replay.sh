set -eo pipefail
sha256sum -c tests/P096/freeze
cd tests/P096
sha256sum -c inputs.sha256
(cd ../P058; python3 pilot.py; python3 original.py)
python3 census.py
python3 pairs.py
(cd independent; python3 check.py)
python3 verify.py
