from pathlib import Path
import gzip,csv,re,collections
base=Path('../../../../analysis/sorting_draft')
c='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
d='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
def inside(a,b):return 0<abs(a-b)<=4
assert inside(1,5) and inside(5,1) and not inside(1,6) and not inside(1,1)
og={}
for line in gzip.open(base/'inputs/og_by_species.tsv.gz','rt'):
 if line.startswith((c,d)):
  k,_,s=line.strip().split('\t')
  og[k]=set(s.split(','))
G=og[c]-og[d]-{'V14PRr1__self_SemiBin_1092'}
assert G==set(Path('../ids').read_text().split()) and len(G)==124
order={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in csv.DictReader(open(base/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
def report(name,genes):
 genomes={j.split('::')[0] for j in genes}
 print(name,len(genes),'genes',len(genomes),'genomes',len({order[g] for g in genomes}-{''}),'orders')
W=collections.defaultdict(set)
for row in gzip.open(base/'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if not row.startswith(c): continue
 _,g,t,i,o,j,a,b,s,x,*_=row.split('\t')
 if g not in G:continue
 assert int(j)-int(i)==int(o)
 f=g+'::'+t+'_'+i
 if o=='0':assert x==f
 if inside(int(i),int(j)):W[f].add(x)
report('copies',W)
short={f for f in W if len(W[f])<8}
report('incomplete',short)
near=set.union(*W.values())
report('all neighbours',near)
flags={}
bycontig=collections.defaultdict(dict)
positions={}
seq={}
copies=set()
for line in gzip.open('../members.gz','rt'):
 if not line.startswith('>'):
  if x in near:seq[x]=seq.get(x,'')+line.strip()
  continue
 x=line[1:].split()[0]
 assert x not in flags
 positions[x]=int(line.split(' # ')[1])
 flags[x]=re.search(r';partial=([01]{2});',line)[1]
 t,i=x.rsplit('_',1)
 bycontig[t][int(i)]=x
 if line.strip().endswith('family='+c):copies.add(x)
assert copies==W.keys()
for f in copies:
 t,i=f.rsplit('_',1)
 ix=bycontig[t]
 assert [ix[k] for k in sorted(ix)]==sorted(ix.values(),key=positions.get)
 assert min(ix)==1 and max(ix)==len(ix)
 assert W[f]=={ix[j] for j in ix if inside(int(i),j)}
P={x for x in near if flags[x]!='00'}
for x in sorted(P):
 t,i=x.rsplit('_',1)
 assert int(i) in (1,max(bycontig[t]))
 print(x,flags[x],order[x.split('::')[0]])
report('partial',P)
report('complete calls',near-P)
print('partial or incomplete',len(gs_union:={x.split('::')[0] for x in P|short}),'genomes',len({order[g] for g in gs_union}-{''}),'orders')
print('complete windows with partials',sum(bool(W[f]&P) for f in copies-short))
print('missing',len(near-flags.keys()))
def gs(X):return {x.split('::')[0] for x in X}
print('genomes with all windows complete',len(G-gs(short)))
print('partial in genomes with all windows complete',len(gs(P)-gs(short)))
print('partial in genomes with incomplete windows',len(gs(P)&gs(short)))
print('missing neighbour slots',sum(8-len(v) for v in W.values()))
print('partial flags',collections.Counter(flags[x] for x in P))
print('window sizes',collections.Counter(map(len,W.values())))
assert near==seq.keys()
ok={x for x,v in seq.items() if v and not (set(v)-set('ACDEFGHIKLMNPQRSTVWY'))}
report('canonical partial',ok&P)
report('canonical complete',ok-P)
print('extra symbols',set(''.join(seq.values()))-set('ACDEFGHIKLMNPQRSTVWY'))
with open('expected.tsv','w') as out:
 for x in sorted(near):
  print(x,flags[x],order[x.split('::')[0]],sep='\t',file=out)
