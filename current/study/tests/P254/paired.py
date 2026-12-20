import csv,statistics as st
from collections import defaultdict,Counter
R={r['gene'].split('::')[0]:r for r in csv.DictReader(open('rows.tsv'),delimiter='\t') if r['status']=='test'}
C=defaultdict(list)
for row in csv.reader(open('controls.tsv'),delimiter='\t'):
 if row[-2]=='test':C[row[0].split('::')[0]].append(row)
print(Counter((a[6],a[2]==a[5]) for rows in C.values() for a in rows))
for adverse in [False,True]:
 D=defaultdict(list)
 for g,rows in C.items():
  rate=st.mean(int(a[8]=='1' or adverse and a[6]=='-' and a[2]==a[5]) for a in rows)
  D[R[g]['order']].append(int(R[g]['hit'])-rate)
 u=list(map(st.mean,D.values()))
 loo=[st.mean(u[:i]+u[i+1:]) for i in range(len(u))]
 print(adverse,len(C),len(D),sum(int(R[g]['hit']) for g in C),sum(int(a[8]) for rows in C.values() for a in rows),st.mean(u),min(loo),max(loo))
print(Counter(r['order'] for r in R.values() if r['hit']=='0'))
