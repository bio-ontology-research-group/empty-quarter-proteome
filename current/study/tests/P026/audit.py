import gzip,csv,collections as C
from pathlib import Path
D=Path('../../../analysis/sorting_draft')
def read(f):return csv.DictReader(f,delimiter='\t')
def loc(g):
 m,t=g.split('::'); c,i=t.rsplit('_',1)
 return m,c,int(i)
counts=C.Counter(); ends=C.Counter(); partial={}
for l in gzip.open('panel.gz','rt'):
 if not l.startswith('>'):continue
 g=l[1:].split()[0];m,c,i=loc(g)
 assert g not in partial and 'partial=' in l
 partial[g]='partial=00' not in l
 counts[m]+=1; ends[m,c]+=1
assert set(counts)==set(open('ids').read().split())
assert all(1<=i<=ends[m,c] for m,c,i in map(loc,partial))
n={r['genome']:int(r['n_proteins']) for r in read(open(D/'inputs/composition_by_genome.tsv')) if r['genome'] in counts}
print(len(counts),len(partial),len(n),sum(counts[m]!=v for m,v in n.items()))
strand={}
for r in read(gzip.open(D/'results/loci_three_families_genes.tsv.gz','rt')):
 if r['genome'] in counts:assert r['gene'] in partial
 strand[r["gene"]]=r["strand"]
hits=C.defaultdict(dict)
for l in open('dom'):
 if l.startswith('#'):continue
 a=l.split();g=a[0];m,c,i=loc(g)
 hits[m][g]=max(hits[m].get(g,0),(int(a[16])-int(a[15])+1)/int(a[5]))
rows=[]
for r in read(open('../P025/calls.tsv')):
 if r['single']!='True':continue
 d=r['domains'].split('|')
 if d[:3]!=['PepSY_TM_like_2','DUF2271','DUF4198']:continue
 if d[3]=='ApbE':k='standard'
 elif not d[3].startswith('!') and {'Flavodoxin_1','NAD_binding_1'}<=set(d[3].split(',')):k='alternative'
 else:continue
 m,c,i=loc(r['gene']);pos=[];raw=[]
 for g,v in hits[m].items():
  _,b,j=loc(g)
  p='unplaced' if b!=c else 'far' if abs(j-i)>5 else '+2' if j-i==2*(1 if strand[r['gene']]=='+' else -1) else 'local'
  raw.append((g,round(v,3),partial[g],p))
  if v>=.7 and not partial[g]:pos.append(p)
 rows.append(dict(genome=m,kind=k,hq=r['hq'],order=r['order'],genus=r['genus'],positions=','.join(sorted(pos)),hits=raw))
with open('calls.tsv','w') as f:
 w=csv.DictWriter(f,rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
for high in (True,False):
 sets=[]
 for k in ('standard','alternative'):
  a=[r for r in rows if r['kind']==k and (not high or r['hq']=='True')]
  sets.append({(r['order'],r['genus']) for r in a if r['genus'][3:]})
  print(high,k,len(a),C.Counter(r['positions'] for r in a))
  if k=='alternative':
   orders=set(r['order'] for r in a)
   for o in sorted(orders):
    b=[r for r in a if r['order']!=o]
    print(o,len(a)-len(b),sum(bool(r['positions']) and not {'local','+2'}.intersection(r['positions'].split(',')) for r in b),len(b))
 print('shared',sets[0]&sets[1])
