set -eo pipefail
export LC_ALL=C
gzip -dc ../P221/bins.gz | awk -F'\t' '{x=","$15",";g[$1]++;a=x~/,MR_MLE_[NC],/;b=x~/,TPP_enzyme_[NMC],/;if(a&&b)m++;if(x~/,MR_MLE_N,/&&x~/,MR_MLE_C,/)r++;if(x~/,TPP_enzyme_N,/&&x~/,TPP_enzyme_M,/&&x~/,TPP_enzyme_C,/)t++}END{print NR,length(g),r,t,m+0;exit !(NR==2484163&&length(g)==557&&r==2285&&t==2346&&!m)}'
python3 - <<'PY'
import ast,csv,requests
print(requests.__version__)
for n,ids in [('mr','PF02746 PF13378'),('tpp','PF02776 PF00205 PF02775'),('all',''),('both','')]:
 u,c,h=ast.literal_eval(open(n+'.meta').read())
 rows=list(csv.DictReader(open(n+'.tsv'),delimiter='\t'))
 print(n,c,h['X-UniProt-Release'],h['X-Total-Results'],len(rows),len(set(x['Entry'] for x in rows)),sum(set(ids.split())<=set(x['Pfam'].split(';')) and x['Reviewed']=='reviewed' for x in rows),h.get('Link'))
PY
