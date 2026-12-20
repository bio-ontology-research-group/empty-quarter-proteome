set -eu
cat external.fa ../P008/eq.fa ../P118/seq.fa > input.fa
hmmsearch -h|head -3
for p in PF00027 PF06210; do hmmsearch --cpu 2 --cut_ga --domtblout $p.dom ../P118/$p.hmm input.fa >/dev/null; done
python3 test.py
python3 verify.py
python3 review/check.py
