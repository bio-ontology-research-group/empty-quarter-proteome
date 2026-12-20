set -eu
cd tests/P256
sha256sum -c freeze inputs.sha256
python3 windows.py > eligibility.log
python3 score.py > result.log
python3 verify.py > verify.log
python3 review/verify.py > independent.log
