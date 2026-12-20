set -eu
python3 - <<'PY'
from Bio import SeqIO
x=str(next(SeqIO.parse('../P031/real.fa','fasta')).seq)
with open('pilot.fa','w') as f:print('>ranked',x,'>reverse',x[::-1],sep='\n',file=f)
PY
hmmsearch --max --cut_ga --domtblout pilot.tbl ../P275/domain.hmm pilot.fa >pilot.log
awk '!/^#/{print $1,$16,$17;if($1!="ranked" || $17-$16+1<61)exit 1;n++}END{if(n!=2)exit 1}' pilot.tbl
