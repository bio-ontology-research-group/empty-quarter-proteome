import csv
def gap(env,cut,h,res): return env-1-cut-res-max(0,h-2)
assert [gap(x,20,2,12) for x in (40,41)]==[7,8]
def dom(f):return {a[0]:(int(a[19]),int(a[15])) for l in open('../P043/'+f+'.dom') if not l.startswith('#') for a in [l.split()]}
e,h=dom('pilotga')['1W7D']
assert gap(e,0,h,12)==0
z=dom('allga')
w=csv.writer(open('gaps.tsv','w'),delimiter='\t')
w.writerow('id order pick optimistic reserve12 reserve16 exact'.split())
rows=[]
for r in csv.DictReader(open('../P116/results.tsv'),delimiter='\t'):
 if int(r['reverse']) or not int(r['both']):continue
 e,h=z[r['id']]
 a,b=sorted(map(int,[r['ps'],r['ns']]))
 vals=[e-1-a,gap(e,b,h,12),gap(e,b,h,16),a==b]
 rows.append((int(r['pick']),vals))
 w.writerow([r['id'],r['order'],r['pick'],*vals])
for pick in [1,0]:
 t=[v for p,v in rows if p>=pick]
 print(len(t),[sum(v[j]>=8 for v in t) for j in range(3)],'exact',sum(v[-1] for v in t),sum(v[-1] and v[1]>=8 for v in t))
