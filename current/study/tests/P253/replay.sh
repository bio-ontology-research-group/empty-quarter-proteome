set -eu
sha256sum -c tests/P253/{freeze,inputs.sha256}
cd tests/P253
python3 run.py >pilot
python3 run.py all >result
(cd review && python3 audit.py >audit.log)
diff <(tail -n+2 pairs.tsv|cut -f1,2,5-7) <(cut -f1-5 review/data.tsv)
echo 'All order, gene, before, after and difference fields agree'
