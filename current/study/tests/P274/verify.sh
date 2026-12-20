awk -F '\t' '$3~/ECO:0000269/ && split($3,a,"TRANSMEM")==2 && !$5 {print $1,$3}' ft_transmem.tsv |tee singles
awk -F '\t' '$4~/ECO:0000269/{n++}END{print n}' ft_lipid.tsv
awk -F '\t' '$3~/ECO:0000269/ && split($3,a,"TRANSMEM")==2 && !$5 && split($3,b,/[ .;]/) && b[2]+0<=20 && b[4]+0<=45 {print $2}' ft_transmem.tsv|grep -oE '[^,]+ \(order\)'|sort|uniq -c
