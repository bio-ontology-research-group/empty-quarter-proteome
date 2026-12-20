set -eu
sha256sum -c tests/P254/freeze
cd tests/P254
sha256sum -c inputs.sha256
python3 census.py >result.log
python3 controls.py >controls.log
python3 paired.py >paired.log
bash verify.sh >verify.log
(cd review; python3 audit.py >audit.log; python3 control.py >control.log)
python3 check.py >check.log
