BEGIN{FS=OFS="\t"
 if(!epi("Epimerase","UDP-glucose 4-epimerase")||epi("Epimerase","UDP-glucuronate decarboxylase")||!gt("Glyco_transf_4","glycosyl transferase")||gt("Glyco_transf_4","glycosyl transferase-like"))exit 1
 print "pilot passed" > "/dev/stderr"}
function epi(d,p){return d~/(^|,)Epimerase(,|$)/ && tolower(p)~/(udp|cdp|gdp|dtdp)-/ && tolower(p)~/epimerase/}
function gt(d,p){return d~/(^|,)Glycos?_trans/ && tolower(p)~/glycosyl[ -]?transferase/ && tolower(p)!~/like|domain/}
NR==FNR{split($4,t,";");ord[$1]=t[4];next}
$1=="38Sr1__self_SemiBin_45::38Sr1_431454_16"{
 k=$2 FS $3 FS $4
 if($5>4 || $5< -4)next
 if(seen[k,$5]++)exit 2
 n[k]++
 if(!$5){all++;if($17=="DUF1003"){ok[k]=1;nh++};o[k]=ord[$2];next}
 if($5>2||$5< -2)next
 if(epi($17,$13))e[k]++
 if(gt($17,$13))g[k]++
 if($17~/(^|,)Epimerase(,|$)/)a[k]++
 if($17~/(^|,)Glycos?_trans/)b[k]++
 if($17~/(^|,)Epimerase(,|$)/ && $17~/(^|,)Glycos?_trans/)both[k]++
 if($17~/(^|,)(Epimerase(,|$)|Glycos?_trans)/)ann[k]=ann[k]" | "$10" "$13" "$17
}
END{for(k in ok)if(n[k]==9){
 print k,o[k],e[k]+0,g[k]+0,a[k]+0,b[k]+0,(a[k]&&b[k]&&a[k]+b[k]-both[k]>=2)+0,ann[k]
}
print all,nh > "/dev/stderr"}
