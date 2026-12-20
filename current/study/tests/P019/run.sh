set -euo pipefail
L=../../literature/P019
zcat "$L"/PF*.gz >models.hmm
zcat "$L"/PF25952.gz | hmmemit -c - >pilot.fa
python3 -c 'from Bio import SeqIO;print(">reverse",str(SeqIO.read("pilot.fa","fasta").seq)[::-1],sep="\n")' >>pilot.fa
hmmsearch --cut_ga --tblout pilot.tbl models.hmm pilot.fa >pilot.log
grep -v '^#' pilot.tbl
test "$(grep -vc '^#' pilot.tbl)" = 1
grep '^DUF7990' pilot.tbl
python3 - <<'PY'
import gzip
from Bio import SeqIO
with gzip.open('members.gz','rt') as f,open('panel.fa','w') as out:
 next(f)
 for i,s in enumerate(sorted(set(str(r.seq) for r in SeqIO.parse(f,'fasta')))):
  print('>s'+str(i),s,'>r'+str(i),s[::-1],sep='\n',file=out)
PY
cat "$L"/P*.fa "$L"/family/WP*.faa >>panel.fa
hmmsearch --cut_ga --domtblout panel.dom models.hmm panel.fa >panel.log
awk '!/^#/{print substr($1,1,1),$4}' panel.dom|sort|uniq -c
grep -E '^(sp|WP)' panel.dom
python3 audit.py >audit.log
bash check.sh >check.log
python3 emit_counts.py >numbers.tex
