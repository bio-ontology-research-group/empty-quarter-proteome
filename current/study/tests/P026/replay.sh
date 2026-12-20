set -eo pipefail
zcat pf.gz >model
hmmemit -c model >toy
{ echo '>reverse'; tail -n+2 toy|tr -d '\n'|rev; } >neg
cat neg >>toy
hmmsearch --cut_ga --tblout pilot.tbl model toy >pilot.log
awk '!/^#/{n++;if ($1!="ApbE-consensus") exit 2} END{if(n!=1)exit 1}' pilot.tbl
bash search.sh
cd ../..
python3 tests/P026/review/check.py >tests/P026/review/results
