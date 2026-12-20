from Bio.SeqUtils.ProtParamData import kd
from pathlib import Path
import csv,re,collections
lit=Path('../../literature/P122')
calls={r['key']:r for r in csv.DictReader(open('calibration.tsv'),delimiter='\t')}
c=collections.Counter()
for f in ['signalp','alpha']:
 for record in (lit/(f+'.fasta')).read_text().split('>')[1:]:
  k,s,t=record.strip().splitlines()
  if '>'+k not in calls:continue
  r=calls.pop('>'+k)
  intervals=[(m.start()+1,m.end()) for m in re.finditer('h+|H+',t)]
  n=sum(90<=a+b<=182 for a,b in intervals)
  assert r['group']==('SP' if f=='signalp' else 'one' if n==1 else 'multi')
  starts=[i for i in range(35,82) if sum(round(kd[x]*10) for x in s[i:i+19])>=304]
  yes=any(j-i>=22 for i in starts for j in starts)
  assert str(yes)==r['hit']
  c[r['group'],yes]+=1
  if n==1 and yes:c['overlapping helices',sum(a<=100 and b>=36 for a,b in intervals)]+=1
assert not calls
print(c)
