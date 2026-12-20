import gzip,csv,collections,sys
print(sys.version)
C,D='ko:K06720','ko:K10674'
def outside(a,i):
 return i>=5 and i+5<len(a) and all(C not in k.split(',') for k in a[i-5:i+6])
assert outside(['-']*11,5) and not outside(['-']*10,5) and not outside([C]+['-']*10,5)
bins={r['bin']:r for r in csv.DictReader(open('../P143/bins.tsv'),delimiter='\t')}
z=collections.defaultdict(list)
for l in gzip.open('../P041/bins.gz','rt'):
 r=l.split('\t')
 if r[0] in bins:z[r[0],r[1]].append((int(r[2]),r[3],r[4],r[5],r[6],r[7],r[13]))
genes=collections.defaultdict(list)
for (g,c),a in z.items():
 a.sort()
 for i,r in enumerate(a):
  if set(r[-1].split(','))&{C,D}:genes[g].append((c,i,r,a))
f=csv.writer(open('flow.tsv','w'),delimiter='\t')
f.writerow('bin order stage same strict'.split())
for g,b in bins.items():
 cs,ds=([v for v in genes[g] if k in v[2][-1].split(',')] for k in [C,D])
 stage='copies';same=strict=0
 if len(cs)==1 and len(ds)==2:
  c,i,r,a=cs[0]
  j=i+(1 if r[3]=='+' else -1)
  local,other=sorted(ds,key=lambda v:v[:2]!=(c,j))
  assert local[:2]==(c,j)
  t,h,s,u=other
  stage='window'
  if outside([x[-1] for x in u],h):
   stage='quality'
   if r[4]!=s[4] and local[2][4]!=s[4] and all(x[-1]==D and x[5] not in ('','-') and int(x[2])-int(x[1])+1 in range(720,1081,3) for x in (local[2],s)):
    stage='eligible';same=int(t==c)
    strict=int(same and b['strict']=='True' and not {a[j-1][5],a[j+1][5]}&{u[h-1][5],u[h+1][5]})
 f.writerow([g,b['order'],stage,same,strict])
