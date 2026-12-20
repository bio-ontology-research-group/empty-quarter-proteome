set -eu
raw=../../../analysis/revision/discovery/raw
diamond version
awk 'NR==2{print ">core\n"$0"\n>reverse";for(i=length;i;i--)printf "%s",substr($0,i,1);print ""}' ../P020/query.fa > q.fa
for db in pilot "$raw/cog";do
 if [ "$db" = pilot ]; then diamond makedb --in ../P020/query.fa -d pilot --quiet; fi
 name=$(basename "$db")
 diamond blastp -d "$db" -q q.fa --ultra-sensitive -k 0 --threads 4 --tmpdir . -e .00001 --outfmt 6 qseqid sseqid pident qstart qend send slen evalue bitscore -o "$name.tsv" --quiet
 if [ "$db" = pilot ];then cat pilot.tsv; test "$(cut -f1 pilot.tsv)" = core;fi
done
awk '$5-$4>=79 && $3>=30 && $3<=70 && $6<=$7-50' cog.tsv >eligible
cut -f2 eligible|sort -u > cog.ids
wc -l cog.tsv eligible cog.ids
if [ -s cog.ids ];then bash ../P017/map.sh;fi
