set -eu
zcat ../../literature/P015/profile/profile.gz >pf.hmm
hmmemit -c pf.hmm >control.fa
python3 -c 'from Bio import SeqIO;print(">reverse",str(SeqIO.read("control.fa","fasta").seq)[::-1],sep="\n")' >>control.fa
hmmsearch --cut_ga --tblout controls.tbl pf.hmm control.fa >controls.log
test "$(grep -vc '^#' controls.tbl)" = 1
grep '^DUF948' controls.tbl
hmmsearch --cut_ga --domtblout hits.dom --noali pf.hmm query.fa >hits.log
hmmsearch --max -T -1000 --domT -1000 --domtblout all.dom --noali pf.hmm query.fa > all.log
