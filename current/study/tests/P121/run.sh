set -eu
sha256sum -c freeze
sha256sum -c inputs.sha256
python3 census.py pilot > pilot.log
python3 census.py > result.log
python3 replay.py > replay.log
python3 check/recount.py > check/report.txt
sha256sum -c outputs.sha256
