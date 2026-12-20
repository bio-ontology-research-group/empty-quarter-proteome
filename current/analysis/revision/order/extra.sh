set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONWARNINGS=ignore::FutureWarning
python full_counts.py
for m in binary full; do
 for i in 0 1 2 3 4; do
  python -u tune.py "$m" "$i" >"$m$i.log" 2>&1 &
 done
done
wait
