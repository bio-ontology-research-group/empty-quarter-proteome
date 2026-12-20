set -eu
cd tests/P258
sha256sum -c freeze inputs.sha256
python3 -c 'import sys,Bio,pandas;print(sys.version,Bio.__version__,pandas.__version__)'
hmmsearch -h|head -2
cat ../P257/PF07884 ../P028/model >models
python3 pilot.py >pilot.log
python3 audit.py >results
(cd review && python3 audit.py >audit.log)
cat results
