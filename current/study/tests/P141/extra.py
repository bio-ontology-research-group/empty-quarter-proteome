import run,csv
from collections import Counter
with open('extra.tsv','w') as f:
 print('gene','pair','signature',sep='\t',file=f)
 c=Counter()
 for r in csv.DictReader(open('../P139/selected.tsv'),delimiter='\t'):
  if r['subset']!='base' or r['pick']!='0':continue
  i=r['gene']; assert i not in {a['id'] for a in run.rows}
  a,b=sorted(run.domains[i]);s=a[2]+b[2]; c[s]+=1
  print(i,s,r['pair'],sep='\t',file=f)
 print(c)
