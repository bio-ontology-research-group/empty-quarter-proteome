set -eu
for p in PF00027 PF06210; do
hmmsearch --cpu 1 --cut_ga --domtblout "$p.dom" "$p.hmm" seq.fa > "$p.log"
done
python3 - <<'PY'
import collections
ids=[s[1:].strip() for s in open('seq.fa') if s.startswith('>')]
def read(p):
 d=collections.defaultdict(list)
 for s in open(p+'.dom'):
  if s.startswith('#'):continue
  t=s.split()
  d[t[0]].append(tuple(map(int,t[19:21])))
 return d
a,b=map(read,['PF00027','PF06210'])
for group in [ids[:50],ids[50:]]:
 print(collections.Counter((len(a[i]),len(b[i])) for i in group))
 for x,y in [(a,b),(b,a)]:
  gaps=[y[i][0][0]-x[i][0][1]-1 for i in group if len(x[i])==len(y[i])==1 and y[i][0][0]>x[i][0][1]]
  print(len(gaps),sorted(gaps))
PY
