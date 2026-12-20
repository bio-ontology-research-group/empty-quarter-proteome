set -eu
for f in ft_transmem ft_lipid; do
curl -sSG https://rest.uniprot.org/uniprotkb/search --data-urlencode "query=(reviewed:true) AND (taxonomy_id:2) AND ($f:*)" -d "size=1&format=tsv&fields=accession,lineage,ft_transmem,ft_lipid,ft_signal"
done
