from pathlib import Path
from collections import Counter
p=Path(__file__).parent
records=[]
for line in (p/'species.tsv').read_text().splitlines():
 g,o,a,b,c,k=line.split('\t')
 assert c=='0'
 records.append([g,o,str(float(a)>=90 and float(b)<5),'other' if k else 'neither',k])
assert records==[l.split('\t') for l in (p/'independent/records.tsv').read_text().splitlines()]
assert len(records)==24 and sorted(Counter(x[-1] for x in records if x[-1]).values())==[1,21]
assert sum(x[1]=='o__Pseudomonadales' and bool(x[-1]) for x in records)==19
print('24 rows agree')
