set -eu
zcat members.gz | awk '/^>/{p=$1==">V14PRr1__self_SemiBin_1092::V14PRr1_227876_1"}p' >edge.fa
python3 - <<'PY'
from Bio import SeqIO
x=SeqIO.read('edge.fa','fasta')
assert 'partial=10' in x.description
with open('query.fa','w') as f:
 print('>positive',next(SeqIO.parse('../P031/real.fa','fasta')).seq,'>edge',x.seq,'>reverse',x.seq[::-1],sep='\n',file=f)
PY
hmmsearch --max --cut_ga --domtblout edge.tbl ../P275/domain.hmm query.fa >edge.log
hmmscan --max --cut_ga --domtblout scan.tbl ../P031/models query.fa >scan.log
awk '$1!~/^#/{print $1,$4,$16,$17,$18,$19,$14}' edge.tbl |sort >forward
awk '$1!~/^#/{print $4,$1,$16,$17,$18,$19,$14}' scan.tbl |sort >reverse
diff forward reverse
cat forward
