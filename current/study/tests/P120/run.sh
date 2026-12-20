set -eu
for p in PF00027 PF9999999 PF06210; do
curl -sSG --max-time 25 https://rest.uniprot.org/uniprotkb/search --data-urlencode "query=(xref:pfam-$p) AND (database:pdb)" -d 'format=tsv&fields=accession,xref_pdb&size=2' -D "$p.headers" -o "$p.tsv"
curl -sS --max-time 25 "https://www.ebi.ac.uk/interpro/api/entry/pfam/$p/" -o "$p.json"
done
