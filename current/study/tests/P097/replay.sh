set -eu
sha256sum -c tests/P097/freeze
cd tests/P097
sha256sum -c inputs.sha256
python3 ../P058/pilot.py
python3 gate.py
(cd independent && python3 check.py)
python3 verify.py
