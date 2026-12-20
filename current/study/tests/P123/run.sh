set -eu
sha256sum -c inputs
python3 pilot.py >pilot.log
python3 pairs.py >local.log
python3 pairs.py challenge >challenge.log
python3 check.py >check.log
sha256sum -c outputs
