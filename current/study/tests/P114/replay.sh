set -eu
cd tests/P114
sha256sum -c inputs.sha256
python3 compare.py > result.log
python3 review/independent.py > review/check.log
python3 check.py >check.log
cmp spwcounts.tex ../../draft/revision/spwcounts.tex
