set -eo pipefail
sha256sum -c freeze
db=../../../analysis/revision/discovery/raw/cog.dmnd
diamond dbinfo -d "$db"
search_cog(){
diamond blastp -d "$db" -q "$1.fa" --very-sensitive -p 4 -k 0 -e 1e-5 -f 6 qseqid sseqid qlen slen qstart qend sstart send evalue bitscore pident full_sseq -o "$1.tsv" --quiet
}
grep -A1 -E '^>yjjx(full|reverse)' ../P193/pilot.fa |grep -v '^--' >pilot.fa
search_cog pilot
awk '($6-$5+1)>=.7*$3{a[$1]++} END{print a["yjjxfull"],a["yjjxreverse"]+0;exit !(a["yjjxfull"]&&!a["yjjxreverse"])}' pilot.tsv
python3 make.py >query.fa
search_cog query
awk '($6-$5+1)>=.7*$3 && ($1!="N"||$5<=30){print $1}' query.tsv|sort|uniq -c
