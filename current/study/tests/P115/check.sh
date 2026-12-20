set -eu
cd "$(dirname "$0")"
gzip -dc ../P028/members.gz | awk -F'\t' 'NR==FNR{if(FNR>1 && $9!="NA"){o[$1]=$2;c[$1]=$9;gap[$1]=$4}next} /^>/{split(substr($0,2),a," ");j=a[1];next} j in o {k=gsub(/C/,"");if(k!=c[j])exit 1; n[o[j]]++;s[o[j]]+=(k>=2);h[k]++;m++;if(gap[j]>=0){t++;v+=(k>=2)}}END{for(i in n)u+=s[i]/n[i];print m,length(n),u/length(n),h[0],h[1],h[2],h[3],v,t; if(m!=65)exit 1}' rows.tsv -
cut -f6,7,9 rows.tsv|grep NA|sort|uniq -c
