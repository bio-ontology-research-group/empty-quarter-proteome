import gzip,csv,platform
from collections import Counter
from pathlib import Path
p=Path('../analysis')
d=p/'sorting_draft/inputs'
def rows(n):
 with gzip.open(d/(n+'.tsv.gz'),'rt') as f:
  for l in f: yield l.rstrip('\n').split('\t')
def ok(i,k,l,n,f,banned):
 return i not in banned and k==f[0] and .9*f[1]<=l<=1.1*f[1] and f[2]<=2*n<=4*f[2]
assert [ok(i,k,l,10,('K',100,10),{'a'}) for i,k,l in [('a','K',100),('b','K',100),('b','L',100),('b','K',111)]]==[False,True,False,False]
print(platform.python_version(),'pilot passed')
a=list(csv.DictReader(gzip.open(p/'revision/biology/results/all_marker_calls.tsv.gz','rt'),delimiter='\t'))
r={x['family']:(x['cog'],x['ko'],x['pfam']) for x in a}
def group(name):
 u,v=[{x['family'] for x in a if x['analysis']==s and x['habitat']=='root-adjacent' and name in x['table2_groups']} for s in ('original','same_batch')]
 for z in (u,v,u&v):print(name,len(z),Counter(r[i][-1] for i in z))
 return u|v,u&v
ban,F=group('AraC regulators')
_,P=group('RND efflux')
K={r[i] for i in F}
A={x[0]:tuple(x[3:6]) for x in rows('og_annot') if tuple(x[3:6]) in K or x[0] in P|F}
assert all(A[i]==r[i] for i in F|P)
G={i:set(s.split(',')) for i,_,s in rows('og_by_species') if i in A}
L={x[0]:float(x[4]) for x in rows('og_composition') if x[0] in A}
print(len(A),len(G),len(L))
T={x[0]:x[3].split(';')[3] for x in csv.reader(open(d/'taxonomy_r232.tsv'),delimiter='\t') if x[0]!='genome'}
def union(z):return set().union(*(G[i] for i in z))
def report(z):return len(z),len({T[g] for g in z}-{'o__',''})
U=union(P); V=union([i for i in P if A[i][-1]!='OEP'])
B=set()
with open('tests/P148/pairs.tsv','w') as out:
 for f in sorted(F):
  ref=A[f],L[f],len(G[f])
  c=[i for i in G.keys()&L.keys() if ok(i,A[i],L[i],len(G[i]),ref,ban)]
  b=G[f]&union(c); B|=b
  print(f,ref,len(c),*[report(z) for z in [G[f],G[f]&V,b,b&V,b&U]])
  for i in sorted(c):
   for g in sorted(G[i]&G[f]):print(f,i,g,T[g],int(g in V),int(g in U),sep='\t',file=out)
print('total',*[report(z) for z in [union(F),union(F)&V,union(F)&U,B,B&V,B&U]])
assert all(len(G[x['family']])==int(x['catalogue_species']) for x in a if x['family'] in F|P)
with open('tests/P148/carriage.tsv','w') as out:
 print('genome','order',*sorted(F),*sorted(P),sep='\t',file=out)
 for g in sorted(union(F)|U):print(g,T[g],*(int(g in G[i]) for i in sorted(F)+sorted(P)),sep='\t',file=out)
print('all seven per family',[(len(G[i]),len(G[i]&U)) for i in sorted(F)])
