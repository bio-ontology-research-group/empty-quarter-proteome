set -euo pipefail
sha256sum -c tests/P152/freeze
python3 tests/P152/count.py | cmp - tests/P152/log
bash tests/P152/check.sh | cmp - tests/P152/check.log
python3 - <<'PY'
import ast,subprocess,pathlib
def normalize(s):
 return [(a,ast.literal_eval(b[:-1])) if sep else a for a,sep,b in (line.partition('Counter(') for line in s.splitlines())]
p=pathlib.Path('tests/P152/review')
assert normalize((p/'results.txt').read_text())==normalize(subprocess.check_output(['python3',p/'recount.py'],text=True))
PY
sha256sum -c tests/P152/hash
