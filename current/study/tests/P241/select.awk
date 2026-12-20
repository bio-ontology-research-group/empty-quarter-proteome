NR==FNR{bin[$1]=1;next}
$1 in bin {
 if($8=="58Sr1__single_SemiBin_123::58Sr1_980504_63")print $1 >"exclude"
 if($1!=b||$2!=c){b=$1;c=$2;i=0}
 i++;k=i%5;id[k]=$7;fam[k]=$8;s[k]=$6;l[k]=$4;r[k]=$5;j[k]=$3
 if(i<5)next
 a=(i+3)%5
 if(j[k]-j[(i+1)%5]!=4 || r[a]-l[a]+1<1053 || r[a]-l[a]+1>2103)next
 n=(i+(s[a]=="+"?2:4))%5
 if(s[n]==s[a])next
 gap=(s[a]=="+"?l[a]-r[n]:l[n]-r[a])-1
 print id[a],id[n],fam[a],fam[n],gap,r[a]-l[a]+1,r[n]-l[n]+1
}
