import csv,gzip,collections as c
p='../../../analysis/sorting_draft/'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[5] for r in csv.DictReader(open(p+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
m='F6Dr2__self_SemiBin_6_sub::F6Dr2_414648_3'
e='51PRr2__self_SemiBin_8::51PRr2_198026_10'
s='62PRr2__single_SemiBin_129::62PRr2_1463652_1'
h={l.split()[3] for l in open('scan') if not l.startswith('#')}
a,b=set(),set()
neigh=c.defaultdict(list)
for l in gzip.open(p+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 t,g,ct,i,j,x,_,_,_,gene,f,_,prod,*_=l.split('\t')
 if t not in [e,m,s]:continue
 if t==m and j=='0':a.add(g)
 if abs(int(x)-int(i))!=1:continue
 if t==m and f==e:b.add(g)
 neigh[t].append((g,gene,prod))
for sub in [a,b]:
 print(len(sub),len({tax[g] for g in sub if tax[g]!='g__'}),sum(tax[g]=='g__' for g in sub))
for t in [e,s]:
 n=neigh[t]
 print(t,len(n),len(set(i for g,i,p in n)),len(set(g for g,i,p in n)),c.Counter(('DUF892' in p,i in h) for g,i,p in n))
print('hits',len(h),'M09',len(h&{r[9] for r in csv.reader(open('windows'),delimiter='\t') if r[0]==m}))
assert len(b)==39 and b<=a and len(a)==48
assert {tax[g] for g in b}=={tax[g] for g in a}
assert {i for g,i,p in neigh[e] if i in h}==h
assert len(h)==6
assert len({g for g,i,p in neigh[e] if 'DUF892' in p})==73
assert len({i for g,i,p in neigh[e] if 'DUF892' in p and i in h})==4
assert not {i for g,i,p in neigh[s]}&h
print('checks passed')
from collections import defaultdict
groups=defaultdict(list)
for r in csv.DictReader(open('loci.tsv'),delimiter='\t'):
 if r['both']=='1':groups[r['genome']].append(r)
assert len(groups)==10 and len({v[0]['order'] for v in groups.values()})==3
eligible=[v for v in groups.values() if len(v)==2 and all(r['edge']==r['nearby']=='0' for r in v)]
assert len(eligible)==3 and len({v[0]['order'] for v in eligible})==2
assert all({r['family'] for r in v if r['prod']=='1'}=={e} for v in eligible)
assert all(len(neigh[t])==k for t,k in [(e,244),(s,96)])
assert set(i for g,i,p in neigh[e] if i in h and 'DUF892' not in p)==set(i for g,i,p in neigh[e] if i in h and p=='hypothetical protein')
assert m not in h
print('eligibility and product labels checked')
