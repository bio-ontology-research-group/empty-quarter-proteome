set -eu
export TMPDIR=$HOME/tmp PYTHONPATH=$PWD/ds/site-packages DEEPSIG_ROOT=$PWD/ds/share/deepsig OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$HOME/tmp/p116-env/bin/python" classes.py
