BEGIN{FS="\t"}
FILENAME==ARGV[1]{family[$2]=$1; genome[$2]=$5;next}
length($1)==1 && $10<=1e-5 && $3>=30 && 10*($5-$4+1)>=7*$6 && 10*($8-$7+1)>=7*$9{
if(FILENAME==ARGV[2]){seen[$1,$2]=1;genes[$2]=1;genomes[genome[$2]]=1;families[family[$2]]=1;n[$1]++}
else if(($1,$2) in seen) kept[$1]++
}
END{print length(genes),length(genomes),length(families);for(i in n)print i,n[i],kept[i]}
