set -eu
head -1 tests/P257/freeze | sha256sum -c -
cd tests/P257
tail -1 freeze | sha256sum -c -
sha256sum -c inputs.sha256
cat PF01370 PF07884 > models
python3 pilot.py > pilot.log
python3 select.py > select.log
python3 pairs.py > results
(cd review && python3 audit.py > audit.log)
python3 verify.py > verify.log
cat verify.log
