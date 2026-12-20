set -eu
sha256sum -c tests/P113/freeze
cd tests/P113
python3 -V
python3 -c 'import Bio;print(Bio.__version__)'
hmmsearch -h|head -2
python3 gate.py >gate.log
python3 locate.py >locate.log
python3 check.py >check.log
cat check.log
