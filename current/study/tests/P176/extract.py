import csv,gzip,sys
m=set(open('../P172/independent/matched').read().split())
rows=[r for r in csv.DictReader(open('../P172/cases.csv')) if r['g'] in m]
keep={r['g'] for r in rows if r['two']=='1'}
assert len(keep)==80 and len(rows)==162
d={};coords={}
for line in gzip.open('../P055/bins.gz','rt'):
 if line.split('\t',1)[0] in keep:
  r=line.rstrip().split('\t')
  d[r[6]]=r
  coords[r[0],r[1],int(r[2])]=r
def pair(b,n):
 r=d[b];j=1 if r[5]=='+' else -1
 a,f=[coords[r[0],r[1],int(r[2])+j*i] for i in [n,n+1]]
 assert a[5]==r[5] and 'ABC_tran' in a[14].split(',')
 return a,f
if 'pilot' in sys.argv:
 r=next(r for r in rows if r['g'] in keep and d[r['b']][5]=='-')
 print(d[r['b']],*pair(r['b'],2+int(r['two'])),sep='\n')
 try:pair(r['b'],1)
 except AssertionError:print('permease rejected')
 else:raise ValueError()
 quit()
out=csv.writer(open('sites.csv','w'))
out.writerow('g order hq focal b a f A F span same'.split())
for r in rows:
 if r['g'] in keep:
  a,f=pair(r['b'],2+int(r['two']))
  out.writerow([r[k] for k in 'g order hq focal b'.split()]+[a[6],f[6],a[7],f[7],int(a[4])-int(a[3])+1,int(a[5]==f[5])])
