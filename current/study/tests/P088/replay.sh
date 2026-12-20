set -eu
(cd ../.. && sha256sum -c tests/P088/freeze)
sha256sum -c gate.freeze
sha256sum -c slurm-17018170.out
(cd seq && sha256sum -c slurm-17018208.out)
python3 count.py
bash scan.sh
python3 compare.py
bash verify.sh
awk '$7{print $1}' paired >long
awk 'NR==FNR{a[$1];next}$1 in a{print $2,$3}' long ../P087/results.tsv|sort|uniq -c
awk '$7{print $4}' paired|sort -n|xargs
awk 'NR==FNR{g[$1]++;next}{assertion+=($3&&(!$5||$6||$4<250||$4>571));if($7){o[$1]++;k++;if($3||$4<1070||$4>1146)exit 1}n+=$3}END{print length(g),n,k,length(o),assertion;exit !(length(g)==31&&n==31&&k==21&&length(o)==21&&!assertion)}' paired paired
