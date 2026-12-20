set -eu
hmmsearch --cpu 1 --max -T 15 --domT 15 --domtblout replay.dom ../P043/fas.hmm ../P198/direct.fa >/dev/null
python3 - <<'PY'
from collections import Counter
import csv,gzip
def tally(path):
 c=Counter();last={}
 for l in open(path):
  if l.startswith('#'):continue
  t=l.split();i=t[0];x,y=int(t[17]),int(t[18])
  if y-x<79:continue
  assert last.get(i,0)<x
  last[i]=y;c[i]+=1
 return c
a=tally('../P198/independent.dom');b=tally('replay.dom')
print(Counter(a.values()),Counter(b.values()))
r={v['gene']:v for v in csv.DictReader(open('results.tsv'),delimiter='\t')}
assert set(a)==set(b)==set(r)
assert all((a[i],b[i])==(int(r[i]['ga']),int(r[i]['low'])) for i in a)
tax={m:(o,f) for _,o,f,c,m in map(str.split,open('../P196/matched.tsv')) if c=='0'}
cl={i:j for i,j in map(str.split,gzip.open('../P198/map.gz','rt')) if i in a}
for c in [a,b]:
 h={i for i in c if c[i]>1};m={i.split('::')[0] for i in h}
 print(len(h),len(m),len({cl[i] for i in h}),{tax[j] for j in m})
 print([(j,r[j]['completeness'],r[j]['contamination']) for j in sorted(h)])
PY
