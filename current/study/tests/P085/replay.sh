set -eu
(cd ../.. && sha256sum -c tests/P085/freeze)
sha256sum -c slurm-17017761.out
cat ../../literature/P085/t.hmm >models
zcat ../../literature/P085/PF.gz >>models
hmmemit -c models >pilot.fa
python3 -c "from Bio import SeqIO; x=list(SeqIO.parse('pilot.fa','fasta')); [print('>rev'+s.id,s.seq[::-1],sep='\n') for s in x]" >>pilot.fa
hmmsearch --max --cut_ga --domtblout pilot.dom models pilot.fa >pilot.log
awk '!/^#/ {if(/^rev/)exit 1;if($1==$4"-consensus" && $16==1 && $17==$6) n++}END{if(n!=2)exit 1}' pilot.dom
python3 run.py >out
bash verify.sh >verification
