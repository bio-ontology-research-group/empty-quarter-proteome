set -euo pipefail
d=../../../analysis/sorting_draft
zcat members.gz|tail -n+2 >raw.fa
hmmpress -f models.hmm
hmmscan --cut_ga --tblout scan.tbl models.hmm raw.fa >scan.log
awk '!/^#/{if ($1!="DUF7990"||seen[$3]++) exit 1}END{print length(seen);if(length(seen)!=153)exit 1}' scan.tbl
awk -F '\t' -v id="$(cat ids)" '
NR==FNR{if($1==id && $5==0)prod[$10]=$13; next}
/^>/{split($0,a," ");key=substr(a[1],2);ok=($0~/partial=00/);next}
{if(!(key in prod)||seen[key]++)exit 1; if(ok){n++;cc+=($0~/CC$/);s[$0]=1;c[prod[key]]++;if(!min||length<min)min=length;if(length>max)max=length}}
END{print length(prod),n,cc,length(s),min,max;for(i in c) print i,c[i]; if(n!=149||cc!=n||length(s)!=142||min!=77||max!=106||c["DNA helicase"]!=83||c["cory-CC-star protein"]!=65||c["-"]!=1)exit 1}' <(zcat "$d/results/shortlist/shortlist_loci_genes.tsv.gz") raw.fa
(cd ../../literature/P019/family && python3 check.py)
