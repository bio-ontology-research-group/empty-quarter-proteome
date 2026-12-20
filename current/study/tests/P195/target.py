import csv,random,statistics
from Bio import SeqIO
from calibrate import hits
random.seed(195)
seq={x.id:str(x.seq) for x in SeqIO.parse('../P116/target.fa','fasta')}
data=list(csv.DictReader(open('../P116/results.tsv'),delimiter='\t'))
rows=[]
for r in data:
 if r['reverse']=='1' or r['both']=='0':continue
 s=seq[r['id']]
 assert s.startswith('M') and len(s)>=40
 cuts=list(map(int,[r['ps'],r['ns']]))
 start=int(r['start'])
 def yes(t):return int(bool(hits(t,cuts,start)))
 def perm():
  a=[x for x in s[1:40] if x!='C']
  random.shuffle(a)
  return 'M'+''.join(x if x=='C' else a.pop() for x in s[1:40])
 pick=int(r['pick'])
 rows.append(dict(id=r['id'],order=r['order'],pick=pick,c=int('C' in s[:40]),motif=int(bool(hits(s,range(40)))),accepted=yes(s),null=sum(yes(perm()) for _ in range(1000)) if pick else ''))
with open('target.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
p=[r for r in rows if r['pick']]
assert len(p)==len({r['order'] for r in p})>=12
for group in [p,rows]:
 print(len(group),*[sum(r[k] for r in group) for k in ['c','motif','accepted']])
pos=sum(r['accepted'] for r in p)
null=statistics.mean(r['null'] for r in p)/1000
print('null',null,'pass',3*pos>=2*len(p) and pos/len(p)-null>=.25)
print('drop',sorted(set(pos-r['accepted'] for r in p)),len(p)-1)
for o in sorted({r['order'] for r in rows}):
 sub=[r for r in rows if r['order']==o]
 print(o,sum(r['accepted'] for r in sub),len(sub))
