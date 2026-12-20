from pathlib import Path
import csv,collections
raw=Path('../../../analysis/revision/discovery/raw')
tax={r[0]:r[-1] for r in csv.reader(open(raw/'assembly.tsv'),delimiter='\t')}
for db in ('negev','cog'):
 rows=list(csv.reader(open(db+'.tsv'),delimiter='\t'))
 assert all(len(r)==7 and float(r[5])<=.001 for r in rows)
 pool=[r for r in rows if float(r[2])>=30 and int(r[4])-int(r[3])+1>=60]
 print(db,len(rows),collections.Counter(r[0] for r in pool))
 assert not any(r[0]=='revD' for r in pool)
 ids=sorted({r[1] for r in pool if r[0]=='D'})
 Path(db+'.ids').write_text(''.join(i+'\n' for i in ids))
 print('unique',len(ids))
 if db=='negev':
  hosts=set(i.split(':')[0] for i in ids)
  print(len(hosts),collections.Counter(tax[i] for i in hosts))
