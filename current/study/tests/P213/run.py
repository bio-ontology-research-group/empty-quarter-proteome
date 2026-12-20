import gzip,csv,hashlib,collections,sys
print(sys.version)
d='../../../analysis/sorting_draft/inputs/'
M='V30PRr1__self_SemiBin_1464::V30PRr1_1521815_49'
F='F27Dr1__single_SemiBin_111::F27Dr1_263647_7'
P='CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8'
def match(x):return sorted(x.split(','))==P.split(',')
assert match(P) and not match(P+',x') and not match(P[:-2])
def rows(p):
 for l in gzip.open(d+p+'.tsv.gz','rt'):yield l.rstrip().split('\t')
a={r[0]:'A' if match(r[5]) else 'B' for r in rows('og_annot') if r[5]=='adh_short' or match(r[5])}
assert a[F]=='A' and a[M]=='B'
print(collections.Counter(a.values()))
a.update({F:'F',M:'M'})
G=collections.defaultdict(set)
for f,_,gs in rows('og_by_species'):
 if f in a:G[a[f]].update(gs.split(','))
print({k:len(v) for k,v in G.items()})
assert len(G['M'])==1405 and len(G['F'])==754
E=set(open(d+'excluded_genomes.txt').read().split())
L=G['M']-G['F']
print(len(L),len(L&G['A']),len(L&G['A']&G['B']))
C=[[],[]]
with open('ids','w') as f:
 for r in csv.DictReader(open(d+'taxonomy_r232.tsv'),delimiter='\t'):
  g=r['genome']
  if g in L and g in G['A'] and g in G['B'] and g not in E and float(r['checkm_completeness'])>=90 and float(r['contamination'])<=5:
   o=r['canonical_gtdb_r232_classification'].split(';')[3][3:]
   if o:C[hashlib.sha256(o.encode()).digest()[-1]%2].append(o);print(g,file=f)
for c in C:print(len(c),len(set(c)))
