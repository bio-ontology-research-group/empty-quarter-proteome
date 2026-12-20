import gzip,csv,collections as c,statistics as st
w={l[6]:l for l in (s.rstrip().split('\t') for s in gzip.open('../P058/window.gz','rt'))}
hits=c.defaultdict(list)
for s in open('replay.dom'):
 if not s.startswith('#'):
  a=s.split()
  assert float(a[13])>=24
  hits[a[3]].append(list(map(int,a[15:21])))
counts=c.Counter()
gaps=[]
families=set()
for r in csv.DictReader(open('../P092/pairs.tsv'),delimiter='\t'):
 if r['f']!='True' or r['hit']!='1':continue
 k,n=r['gene'].rsplit('_',1)
 id=k+'_'+str(int(n)+(1 if w[r['gene']][5]=='+' else -1))
 assert w[id][14]=='Usp' and w[id][7]==r['partner']
 h=sorted(hits[id],key=lambda x:x[2])
 if len(h)==1:counts['one']+=1;continue
 assert len(h)==2 and h[0][3]<h[1][2]
 short=tuple(i+1 for i,(a,b,*_) in enumerate(h) if b-a<111)
 counts[short]+=1
 if not short:families.add(r['partner'])
 for i in short:
  a,b,s,e,u,v=h[i-1]
  gaps.append(v-u-e+s)
print(counts,len(families),st.median(gaps),min(gaps),max(gaps))
assert sum(counts.values())==87 and counts[()]==22
