import csv,gzip,sys,collections as c
print(sys.version)
a,b=open('tests/P036/ids').read().split()
def hit(f,o):return f==b and abs(o)<=4
assert hit(b,-4) and not hit(b,5) and not hit('other',1)
p='../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'
w=c.defaultdict(dict)
with gzip.open(p,'rt') as f:
 next(f)
 for line in f:
  if not line.startswith((a+'\t',b+'\t')):continue
  t,g,ct,i,o,j,_,_,_,gene,k,*_=line.split('\t')
  if abs(int(o))<=4:
   assert int(j)==int(i)+int(o)
   w[t,g,ct,i][int(o)]=(k,gene)
r={x['id']:x for x in csv.DictReader(open('tests/P036/calls.tsv'),delimiter='\t') if x['rev']=='0'}
d=c.defaultdict(lambda:c.defaultdict(list))
for (t,g,ct,i),v in w.items():
 k,gene=v[0]
 assert k==t and r[gene]['label']==('M32' if t==a else 'M33')
 d[g][t].append((gene,v))
assert set(r)=={v[0][1] for v in w.values()} and len(r)==len(w)
out=[]
for g,z in sorted(d.items()):
 if len(z)<2:continue
 x={(id1,id2,o) for id1,v in z[a] for o,(k,id2) in v.items() if hit(k,o)}
 assert x=={(id2,id1,-o) for id1,v in z[b] for o,(k,id2) in v.items() if k==a}
 u,h=[all(len(v)==9 for _,v in z[t]) for t in (a,b)]
 out.append(dict(genome=g,order=r[z[a][0][0]]['order'],linked=int(bool(x)),upper=int(bool(x) or not(u or h)),full=int(u and h),completeA=int(u),completeB=int(h)))
assert len(out)==80
with open('tests/P039/bins.tsv','w') as f:
 writer=csv.DictWriter(f,out[0],delimiter='\t')
 writer.writeheader();writer.writerows(out)
for subset in [out,[x for x in out if x['full']]]+[[x for x in out if x['order']!=k] for k in sorted(set(x['order'] for x in out if x['order']))]:
 print(len(subset),*[sum(x[k] for x in subset) for k in ('linked','upper','full')])
