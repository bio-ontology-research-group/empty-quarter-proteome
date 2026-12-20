set -eu
gzip -dc model.gz >model
gzip -dc members.gz|awk '!/^>/||NF>1' >real.fa
python3 - <<'PY'
from Bio import SeqIO
s=SeqIO.to_dict(SeqIO.parse('real.fa','fasta'))
assert set(s)==set(open('ids_all').read().split())
with open('all.fa','w') as f:
 for i,v in s.items():
  print('>'+i,v.seq,'>rev'+i,v.seq[::-1],sep='\n',file=f)
PY
hmmemit -c model >pilot.fa
awk 'NR==1{print ">reverse";next}{for(i=length;i;i--)printf "%s",substr($0,i,1);print ""}' <(hmmemit -c model|awk 'NR==1{print;next}{printf "%s",$0}END{print ""}') >>pilot.fa
hmmsearch --cut_ga --domtblout pilot.tsv model pilot.fa >pilot.log
test "$(grep -vc '^#' pilot.tsv)" = 1
grep '^DUF892' pilot.tsv
hmmsearch --cut_ga --domtblout hits model all.fa >score.log
hmmpress -f model
hmmscan --cut_ga --domtblout scan model all.fa >scan.log
diff <(awk '!/^#/{print $1,$18,$19}' hits|sort) <(awk '!/^#/{print $4,$18,$19}' scan|sort)
! grep '^rev' hits
