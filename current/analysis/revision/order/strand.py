import gzip
genes={}
with gzip.open('coords.gz') as f:
 for l in f:
  g,a,b,s=l.split()
  assert s in (b'1',b'-1') and g not in genes
  genes[g]=(int(a),s)
out=bytearray()
with gzip.open('cluster.gz') as f:
 for l in f:
  g=l.split()[1]
  pos,s=genes[g];c,i=g.rsplit(b'_',1)
  if int(i)>1 and c+b'_'+str(int(i)-1).encode() in genes:
   assert genes[c+b'_'+str(int(i)-1).encode()][0]<=pos
  out.append(s[0])
assert len(genes)==len(out)
gzip.open('strand.gz','wb').write(out)
