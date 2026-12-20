import gzip,csv,collections,json
from pathlib import Path
C=collections.Counter
rows=[dict(r,part=p) for p in ['0','1','-1'] for r in csv.DictReader(open(p+'.tsv'),delimiter='\t')]
raw=gzip.open('members.gz','rt').read().split('>')[1:]
seq={r.split()[0]:('partial=00' in r.splitlines()[0],''.join(r.splitlines()[1:])) for r in raw}
ids={y:x for x,y in map(str.split,open('ids'))}
n=C(ids.values())
assert len(raw)==len(seq)==len(rows)==len(ids) and set(seq)==set(ids)=={r['gene'] for r in rows}
orders=sorted(set(r['order'] for r in rows)-{''})
reason=C()
for r in rows:
 g=r['gene']
 ok,s=seq[g]
 assert len(s)==int(r['length']) and ids[g]==r['genome'] and n[ids[g]]==int(r['copies'])
 assert int(r['part'])==(orders.index(r['order'])%2 if r['order'] else -1)
 if not ok or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):
  assert r['pair']==r['reverse']=='?'
  continue
 assert r['reverse']=='-'
 a,b=json.loads(r['maps'])
 if any(x[0]<150 or x[1]<250 for x in [a,b]):k='score'
 elif min(a[2:4]+b[2:4])<0:k='gap'
 elif a[2:4]!=b[2:4]:k='disagree'
 elif min(a[4:]+b[4:])<4:k='flank'
 else:k='call'
 reason[k]+=1
 assert r['pair']==(''.join(s[i] for i in a[2:4]) if k=='call' else '-')
print(len(rows),len(n),len(orders),reason)
for z in [rows,[r for r in rows if r['copies']!='1'],[r for r in rows if r['copies']=='1']]:
 print(len(z),len(set(r['genome'] for r in z)),C(r['pair'] for r in z))
for p in ['0','1','-1']:
 for clean in [False,True]:
  z=[r for r in rows if r['part']==p and r['copies']=='1' and r['pair']!='?' and (not clean or r['flag']=='False')]
  print(p,clean,len(z),C(r['pair'] for r in z))
  for o in orders:
   v=[r['pair'] for r in z if r['order']==o]
   m=len(v)-v.count('-')
   if m>=10 and m*2>=len(v):print(o,len(v),m,v.count('HC'))
v=[json.loads(r['maps']) for r in rows if r['maps']!='?' and all(x[0]>=150 and x[1]>=250 for x in json.loads(r['maps']))]
for j in [2,3]:
 print(C((a[j]<0,b[j]<0,a[j]==b[j]) for a,b in v))
print('second concordant',C(seq[r['gene']][1][a[3]] for r in rows if r['maps']!='?' for a,b in [json.loads(r['maps'])] if [a,b] in v and a[3]==b[3]>=0))
