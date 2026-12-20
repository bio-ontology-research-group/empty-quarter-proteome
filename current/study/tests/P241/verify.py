import csv,collections,statistics
from fractions import Fraction
def table(path): return list(csv.DictReader(open(path+'.tsv'),delimiter='\t'))
hits={t[3] for l in open('verify.dom') if not l.startswith('#') for t in [l.split()] if int(t[16])+1-int(t[15])>=64}
x=table('results')
seen=table('../P239/pairs')
assert hits=={r[k] for r in x for k,v in [('near','A'),('other','B')] if r[v]=='True'}
assert {r['near'] for r in seen if r['hit']=='True'}&{r[k] for r in x for k in ('near','other')}==hits&{r['near'] for r in seen}
print('old bins, focal and comparator overlap',len(set(r['bin'] for r in x)&set(r['bin'] for r in seen)),*[len({r[k] for r in x}&{r['anchor'] for r in seen}) for k in ['focal','alt']])
assert {r['bin']:int(r['matched']) for r in csv.DictReader(open('review/bins.tsv'),delimiter=' ') if int(r['matched'])}==collections.Counter(r['bin'] for r in x)
def estimate(rows,name):
 def val(r):return int(r['near'] in hits)-int(r['other'] in hits)
 def avg(rs,keys):
  if not keys:return Fraction(sum(map(val,rs)),len(rs))
  return statistics.mean(avg([r for r in rs if r[keys[0]]==s],keys[1:]) for s in {r[keys[0]] for r in rs})
 d={o:avg([r for r in rows if r['order']==o],['bin','focal'])*100 for o in {r['order'] for r in rows}}
 assert all(abs(d[r['order']]-float(r['delta']))<1e-10 for r in table(name))
 drop=[statistics.mean(v for k,v in d.items() if k!=o) for o in d]
 print(name,len(d),statistics.mean(d.values()),*[round(float(a),1) for a in (statistics.mean(d.values()),min(drop),max(drop))])
estimate(x,'all')
for k,v,n in [('copies','1','single'),('copies','1','multi'),('flag','False','clean'),('diag','1','diag')]:
 estimate([r for r in x if (r[k]==v)!=(n=='multi')],n)
