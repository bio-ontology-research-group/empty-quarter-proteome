set -eu
gzip -dc ../P020/members.gz | awk '/^>/{ok=/partial=00/;id=substr($1,2);next}ok{
 t=substr($0,length-49);max=-1
 for(i=1;i<=32;i++){
 a=substr(t,i,19); n=gsub(/[AVILMFWY]/,"",a)
 if(n>max){max=n;b=i}}
 print id,max,b-1,+(t~/PW/),+(max>=12 && substr(t,b+7,6)~/PW/)
}' |sort > secondary
sort counts.tsv|tr '\t' ' ' |diff - secondary
awk '{n++;a+=$2>=12;b+=$4;c+=$5}END{print n,a,b,c}' secondary
awk 'NR==FNR{score[$1]=$2;next} $7=="True"{
 t=$NF; yes=no=0
 for(i=1;i<=32;i++){
 a=substr(t,i,19)
 if(gsub(/[AVILMFWY]/,"",a)==score[$1] && score[$1]>=12){
 if(substr(t,i+7,6)~/PW/)yes++;else no++}}
 unstable+=yes&&no; robust+=yes&&!no;anyhit+=yes>0
}END{print unstable,robust,anyhit}' secondary ../P020/calls.tsv
