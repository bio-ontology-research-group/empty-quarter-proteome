set -eu
export TMPDIR=$HOME/tmp PYTHONPATH=$PWD/../P116/ds/site-packages DEEPSIG_ROOT=$PWD/../P116/ds/share/deepsig OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for model in gramp gramn; do
 "$HOME/tmp/p116-env/bin/python" -m deepsig.deepsig -t 1 -k "$model" -f "$1.fa" -o "$1.$model"
done
