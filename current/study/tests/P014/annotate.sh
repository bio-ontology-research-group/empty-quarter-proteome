set -eu
python3 select_genes.py
diamond version
diamond blastp -d ../../../analysis/revision/discovery/raw/cog.dmnd -q final.fa --sensitive -k 1 -e 1e-4 -p 6 --tmpdir . -f 6 qseqid sseqid pident length qlen evalue stitle -o final.tsv
