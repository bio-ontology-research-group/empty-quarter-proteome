set -eo pipefail
gzip -dc ../P045/members.gz | awk 'NR==FNR{a[$3]="family";a[$4]="new";next} /^>/{g=substr($1,2);next} g in a{for(i=1;i<=length($0)-25;i++)if(substr($0,i,4)~/C..C/ && substr($0,i+21,4)~/C..C/){n[a[g]]++;if(substr($0,i+15,1)=="R"&&substr($0,i+25,1)~/[KQ]/)m[a[g]]++}} END{for(k in n)print k,n[k],m[k]+0}' pairs.tsv - |sort
(cd review; python3 audit.py |diff counts.txt -)
