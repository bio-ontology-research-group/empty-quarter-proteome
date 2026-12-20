import gzip
ids=set()
for line in open('cog.tsv'):
 q,s,i,a,b,z,n,e,_=line.split()
 if 30<=float(i)<=70 and int(b)-int(a)+1>=80 and int(n)-int(z)>=50 and float(e)<=1e-5:
  assert q=='core'
  ids.add(s)
assert ids==set(open('cog.ids').read().split())
pairs={(t[5],t[3]) for t in map(str.split,open('loci.tsv'))}
unique={k:next(iter(v)) for k in ids if len(v:={a for j,a in pairs if j==k})==1}
print(len(ids),len(unique),ids-set(unique))
print(sorted(set(l.split(';')[3] for l in gzip.open('taxonomy.gz','rt') if l.split()[0][3:] in unique.values())))
