import json
from Bio.SeqUtils.ProtParamData import kd
for p in ['PF00027','PF06210']:
 print(p,json.load(open(p+'.json'))['metadata']['counters'])
f=open('../P008/eq.fa')
for l in f:
 if l.strip().endswith('::38Sr1_431454_16'):
  s=next(f).strip()
  assert len(s)==184
  for a,b in [(1,49),(50,147),(148,184)]:
   print(a,b,max((sum(kd[x] for x in s[i:i+19])/19,i+1,s[i:i+19]) for i in range(a-1,b-18)))
  break
