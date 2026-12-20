import gzip,re,csv,collections
seq={x.split()[0]:''.join(x.splitlines()[1:]) for x in gzip.open('members.gz','rt').read().split('>') if x}
rows=list(csv.reader(open('positions.tsv'),delimiter='\t'))
assert len(rows)==len(seq)==66
def verify(d):
 for g,o,i,f,k,l,p in rows:
  m=re.search('KIGGT',d[k][:50])
  assert int(p)==(m.start()+1 if m else 0)
verify(seq)
k=rows[0][4]
try:verify(dict(seq,**{k:'A'*50 if int(rows[0][-1]) else 'KIGGT'}))
except AssertionError:print('planted error rejected')
else:raise ValueError
print(collections.Counter((o,i,int(p)>0) for g,o,i,f,k,l,p in rows))
x=list(csv.reader(open('pairs.tsv'),delimiter='\t'))
import itertools,statistics
for i in [3,7]:
 byorder=collections.defaultdict(list)
 for r in x:byorder[r[1]].append(r[i])
 print(statistics.mean(sum(a.count(k)*b.count(k) for k in set(a))/(len(a)*len(b)) for a,b in itertools.combinations(byorder.values(),2)))
