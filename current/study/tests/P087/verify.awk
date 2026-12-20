BEGIN{FS="\t"}
$1~/34084_13$/{
 g=$2
 if($5==0){n[g]++;dir[g]=($9=="+"?1:-1)}
 if($5>=-2&&$5<=2){
 count[g]++
 if($5&&($16=="ko:K05343"||$16=="ko:K00156")){
 key=g SUBSEP $16
 k[key]++;pos[key]=$5;strand[key]=($9=="+"?1:-1)
 }
 }
}
END{
 for(g in n)if(n[g]==1&&count[g]==5){
 eligible++
 a=g SUBSEP "ko:K05343";b=g SUBSEP "ko:K00156"
 if(k[a]==1){na++;if(pos[a]==dir[g]&&strand[a]==dir[g])ea++}
 if(k[b]==1){nb++;if(pos[b]==-2*dir[g]&&strand[b]==dir[g])eb++}
 if(k[a]&&k[b])joint++
 }
 print eligible,na,ea,nb,eb,joint+0
 exit !(eligible==382&&na==53&&ea==23&&nb==34&&eb==2&&!joint)
}
