set -euo pipefail
(cd ../.. && sha256sum -c tests/P226/freeze)
bash score.sh tiny >pilot.log 2>&1
for m in gramn gramp; do cmp tiny.$m ../P116/tiny.$m; done
python3 prep.py >prep.log
bash replay.sh >independent.log 2>&1
python3 independent.py >independent.check
bash score.sh target >target.log 2>&1
python3 count.py >count.log
python3 verify.py >verify.log
