import csv,gzip
from collections import Counter
from pathlib import Path
src=Path('../../P198')
m=Path('../../P043/ids').read_text().strip()
bins={}
for l in open('../../P196/matched.tsv'):
 site,o,f,c,b=l.split()
 assert bins.setdefault(b,(o[3:],int(c)))==(o[3:],int(c))
quality={r['mag']:float(r['completeness'])>=90 and float(r['contamination'])<=5 for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/genome_traits.tsv'),delimiter='\t')}
samples={r["mag"]:r["sample"] for r in csv.DictReader(open("../../../../analysis/sorting_draft/inputs/genome_traits.tsv"),delimiter="\t")}
selected={r['gene']:r for r in csv.DictReader(open('../../P228/scores.tsv'),delimiter='\t') if r['cluster'] and r['yes']=='True'}
alts={r['cluster'] for r in selected.values()}
assert len(selected)==14 and len(alts)==6 and m not in alts
def hits(which):
 h=set()
 for line in open(src/which):
  if line.startswith('#'):continue
  t=line.split()
  assert t[4]=='PF02469.29'
  if int(t[18])-int(t[17])+1>=80:h.add(t[0])
 return h
h=hits('all.dom')
assert h==hits('confirm.dom') and not any(g.startswith('rev') for g in h)
def mag(g):return g.split('::')[0]
fam={}
for line in gzip.open(src/'map.gz','rt'):
 g,k=line.split()
 if g in h or k in alts or k==m:
  assert g not in fam
  fam[g]=k
assert h<=fam.keys()
for g,r in selected.items():
 assert g in h and fam[g]==r['cluster'] and bins[mag(g)]==(r['order'],0)
coords={}
complete=set()
for line in gzip.open(src/'members.gz','rt'):
 if line.startswith('>'):
  g=line[1:].split()[0]
  if g in fam:
   assert g not in coords
   a,b=map(int,line.split('#')[1:3])
   coords[g]=(g.rsplit('_',1)[0],a,b)
   ok='partial=00' in line
 elif g in fam and ok and set(line.strip().rstrip('*'))<=set('ACDEFGHIKLMNPQRSTVWY'):complete.add(g)
assert coords.keys()==fam.keys() and h<=complete
close=set()
for line in open(src/'sim'):
 g,j,x,y,L,I,G,E=line.split()
 if float(E)<=1e-5 and int(I)/int(L)>=.7 and (int(L)-int(G))/max(int(x),int(y))>=.8:close.add(g)
pos={mag(g):g for g in h if fam[g]==m}
assert set(pos)=={b for b in bins if bins[b][1]} and len(pos)==53==sum(v==m for v in fam.values())
print('bins, hits',len(bins),len(h))
for o in sorted({v[0] for v in bins.values()}):
 B={b for b in pos if bins[b][0]==o}
 A={g for g in fam if mag(g) in B and fam[g] in alts}
 F={g for g in h if mag(g) in B and fam[g]!=m}
 for g in sorted(F):
  s,x,y=coords[g];t,u,v=coords[pos[mag(g)]]
  if s==t:assert y<u or v<x
  if g in A: print(g,fam[g],quality[mag(g)],s==t,g in close,'source',sorted({r['order'] for r in selected.values() if r['cluster']==fam[g]}))
 print(o,'bins good bins, alt total incomplete missing, other proteins bins clusters',len(B),sum(quality[b] for b in B),len(A),len(A-complete),len((A&complete)-h),len(F-A),len(set(map(mag,F-A))),len({fam[g] for g in F-A}))
for good in (False,True):
 F={g for g in h if mag(g) in pos and fam[g]!=m and (not good or quality[mag(g)])}
 print('good only',good)
 print("carrier bins, alternative samples",sum(not good or quality[b] for b in pos),sorted({samples[mag(g)] for g in F if fam[g] in alts}))
 for H in (F,{g for g in F if fam[g] in alts},{g for g in F if fam[g] not in alts}):
  print('proteins bins orders clusters close same',len(H),len(set(map(mag,H))),len({bins[mag(g)][0] for g in H}),len({fam[g] for g in H}),len(H&close),sum(coords[g][0]==coords[pos[mag(g)]][0] for g in H))
