set -eu
cmp <(grep '^>' ../P198/direct.fa|sort) <(sed 's/^/>/' ../P198/direct|sort)
cp ../P198/direct.fa independent.fa
bash score.sh independent
