import gzip,csv
rows=list(csv.DictReader(open('scores.csv')))
genes={r[i] for r in rows for i in 'xyuv'}
index={}
for r in csv.reader(gzip.open('../P052/bins.gz','rt'),delimiter='\t'):
 index[r[6]]=r
def pair(g):
 r=index[g]
 prefix,n=g.rsplit('_',1)
 d=1 if r[5]=='+' else -1
 a,b,c=[index[prefix+'_'+str(int(n)+k*d)] for k in (-2,-1,1)]
 assert b[11]=='COG3795' and r[11]=='COG4941' and r[5]==b[5]
 return a,c
def match(l,r,col):
 return [int(a[col]==b[col]) if col==7 or all(t[col].startswith('COG') for t in (a,b)) else None for a,b in zip(pair(l),pair(r))]
assert len(rows)==70 and len({r[k] for r in rows for k in 'gh'})==29
for col in (7,11):
 z=[match(r['x'],r['y'],col)+match(r['u'],r['v'],col) for r in rows]
 print(col,[sum(x==1 for x in l) for l in zip(*z)],sum(None not in l[:2] for l in z),sum(None not in l for l in z))
 assert not any(all(l[:2]) or all(l[2:]) for l in z)
