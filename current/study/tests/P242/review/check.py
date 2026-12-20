import csv,gzip,collections
def rows(s):return csv.DictReader(open('../../P'+s+'.tsv'),delimiter='\t')
meta={r['gene']:r for x in (-1,0,1) for r in rows('046/'+str(x))}
def hits(path):
 return {w[0] for l in open('../../P'+path+'.dom') if not l.startswith('#') for w in [l.split()] if w[4]=='PF01638.24' and int(w[16])-int(w[15])+1>=64}
a=hits('239/all')
b=hits('241/single')|hits('241/multi')
found={}
nf={}
def get(src,anchor,call,h):
 ids=set()
 for r in rows(src):
  if anchor=='anchor' and r['focal']!='True': continue
  if anchor=='focal':assert r['matched']=='1'
  k=r[anchor];d=meta[k]
  assert d['genome']==r['bin'] and d['order']==r['order']
  n=r['near'];flag=n in h
  assert flag==(r[call]=='True')
  assert found.setdefault(k,(n,flag))==(n,flag)
  if anchor=='anchor':nf[k]=r['nf']
  ids.add(k)
 return ids
x=get('239/pairs','anchor','hit',a)
y=get('241/results','focal','A',b)
for l in gzip.open('../../P241/candidates.gz','rt'):
 k,n,_,fam,*_=l.split()
 if k in y:
  assert n==found[k][0]
  assert nf.setdefault(k,fam)==fam
for name,s in [('239',x),('241',y),('overlap',x&y),('union',x|y)]:
 p={i for i in s if found[i][1]}
 c={i for i in p if meta[i]['flag']=='False'}
 print(name,'all',len(s),'hits',len(p),'clean',len(c),'bins',len({meta[i]['genome'] for i in c}),'orders',len({meta[i]['order'] for i in c}))
print(collections.Counter(nf[i] for i in sorted(c)))
print(collections.Counter(meta[i]['order'] for i in sorted(c)))
