import csv,gzip,statistics as st,collections
h={l.split()[0][1:]:l.split() for l in gzip.open('members.gz','rt') if l.startswith('>')}
windows=collections.defaultdict(dict)
for r in csv.DictReader(open('../P059/loci'),delimiter='\t'):
 windows[r['genome'],r['contig'],r['focal_index']][int(r['offset'])]=r['gene']
data={w[0]:w for w in windows.values()}
def short(i,j):
 a,b=h[i],h[j]
 return int(min(int(a[4]),int(b[4]))-max(int(a[2]),int(b[2]))+1 in (1,4))
orders=collections.defaultdict(list)
for r in csv.DictReader(open('results.tsv'),delimiter='\t'):
 w=data[r['id']]
 s=int(h[w[0]][6])
 vals=[]
 for i in range(-5,4):
  if set(range(i,i+3))&{0,-s,-2*s} or not all(j in w for j in range(i,i+3)):continue
  genes=[w[j] for j in range(i,i+3)]
  if len({h[g][6] for g in genes})>1 or not all('partial=00' in h[g][8] for g in genes):continue
  a,b,c=genes
  vals.append((short(b,c)-short(a,b))*int(h[a][6]))
 assert len(vals)==int(r['n'])
 if vals:
  assert abs(st.mean(vals)-float(r['background']))<1e-8
  orders[r['order']].append(int(r['delta'])-st.mean(vals))
print(sum(map(len,orders.values())),len(orders),st.mean(map(st.mean,orders.values())))
