set -eo pipefail
p=../../../analysis
d=$p/sorting_draft/inputs
sha256sum -c freeze
sha256sum -c slurm-17018443.out
awk -F'\t' 'NR>1&&!$0{exit 1} $16=="False"{print $1,$2,$12}' "$p/revision/flags/remove/comparison.tsv"
zcat bins.gz|awk -F'\t' '($8=="F41Dr3__self_SemiBin_295::F41Dr3_145410_8"||$8=="51Dr3__self_SemiBin_150::51Dr3_644298_8"){print $1,$7,$8,$15}' >anchors
python3 check.py
