set -eu
sha256sum -c tests/P027/{freeze,diagnostic.freeze}
(cd tests/P027 && python3 census.py pilot && python3 census.py && python3 span.py)
python3 -B tests/P027/review/verify_span.py
python3 -B tests/P027/verify.py
sha256sum -c tests/P027/manifest
cmp tests/P027/vkcounts.tex draft/revision/vkcounts.tex
