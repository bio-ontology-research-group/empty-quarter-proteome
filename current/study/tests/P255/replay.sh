set -eu
sha256sum -c tests/P255/freeze
(cd literature/P255; python3 check.py)
cd tests/P255
sha256sum -c inputs.sha256
python3 extract.py > eligibility.log
python3 score.py > result.log
bash verify.sh >verify.log
(cd audit; bash extract.sh; python3 check.py >feasibility.log; python3 check.py score >score.log)
