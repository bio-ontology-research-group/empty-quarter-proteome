set -eu
for p in PF00027 PF06210; do
curl -fsSL --retry 1 --max-time 35 "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/$p/?annotation=hmm" > "$p.gz"
file "$p.gz"
gzip -dc "$p.gz" > "$p.hmm"
done
