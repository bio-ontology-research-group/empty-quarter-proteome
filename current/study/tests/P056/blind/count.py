import gzip, collections
groups=dict()
for line in gzip.open("members.gz","rt"):
 if line.startswith(">"):
  key=line.split()[0][1:]
  if "#" not in line: family=key
  else:
   assert key not in groups
   groups[key]=(family,";partial=00;" in line)
print(len(groups),len(set(k for k,b in groups.values())),sum(b for k,b in groups.values()))
hits=[]
for file in ("hmmscan.tbl","hmmsearch.tbl"):
 n={}; c={}
 for line in open(file):
  if line.startswith("#"):continue
  t=line.split()
  p,k=(t[0],t[3]) if file.startswith("hmmscan") else (t[3],t[0])
  assert k in groups
  span=int(t[16])-int(t[15])+1
  if p=="YetF_N" and span>=39:n[k]=min(n.get(k,99999),int(t[18]))
  if p=="YetF_C" and span>=61:c[k]=max(c.get(k,0),int(t[17]))
 hits.append({k for k in n.keys()&c.keys() if n[k]<c[k] and groups[k][1]})
assert hits[0]==hits[1]==set(open('dual').read().split())
for pool in (groups,hits[0]):
 d=collections.defaultdict(set)
 for gene in pool:d[gene.split('::')[0]].add(groups[gene][0])
 print(len(pool),len(d))
 a,b=['58Sr1__single_SemiBin_18::58Sr1_736255_2','59PRr1__single_SemiBin_95::59PRr1_90562_69']
 print('both',sum({a,b}<=x for x in d.values()))
 for g in a,b:
  print(g,sum(groups[k][0]==g for k in pool),sum(g in x for x in d.values()),sum(g in x and len(x)>1 for x in d.values()))
