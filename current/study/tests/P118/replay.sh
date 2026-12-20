set -eu
cat PF*.hmm > both.hmm
hmmpress -f both.hmm
hmmscan --cpu 1 --cut_ga --domtblout reverse.dom both.hmm seq.fa > reverse.log
awk '!/^#/{print $4,$2,$20,$21}' reverse.dom |sort > rev
awk '!/^#/{print $1,$5,$20,$21}' PF*.dom |sort > fwd
diff fwd rev
awk '$2~/PF00027/{a[$1]=$4} $2~/PF06210/ && ($1 in a){print $3-a[$1]-1}' rev|sort|uniq -c
sha256sum proteins.tsv seq.fa PF*.hmm
