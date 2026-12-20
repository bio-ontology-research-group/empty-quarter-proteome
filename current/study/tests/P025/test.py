import csv,gzip,collections as C
from pathlib import Path
D=Path('../analysis/sorting_draft')
P,U,A='PepSY_TM_like_2','DUF4198','ApbE'
def classify(r):
 if -1 not in r or 1 not in r:return 'edge'
 if r[-1]!=P:return 'other_left'
 if r[1]==A:return 'direct'
 if 2 not in r:return 'edge2'
 if r[2]!=A:return 'other_right'
 if r[1]==U:return 'exact'
 return 'reverse' if r[1]==None else 'unlabelled' if r[1]=='-' else 'other_middle'
def orient(g):
 s=g[0]['strand']
 return {i*(1 if s=='+' else -1):x for i,x in g.items()}
def call(g):
 return classify({i:x['pfam'] if x['strand']==g[0]['strand'] else None for i,x in g.items()})
for s,d in [('+',1),('-',-1)]:
 t={i*d:dict(pfam=p,strand=s) for i,p in enumerate([P,'X',U,A],-1)}
 assert call(orient(t))=='exact'
 t[d]['strand']='-' if s=='+' else '+'
 assert call(orient(t))=='reverse'
 del t[2*d]
 assert call(orient(t))=='edge2'
 t[d]=dict(pfam=A,strand=s)
 assert call(orient(t))=='direct'
print('controls passed')
tab=lambda f:csv.DictReader(f,delimiter='\t')
tax={r['genome']:r for r in tab(open(D/'inputs/taxonomy_r232.tsv'))}
groups=C.defaultdict(dict)
for x in tab(gzip.open(D/'results/loci_three_families_genes.tsv.gz','rt')):
 if x['focal_family']!='45PRr2__self_SemiBin_469_sub::45PRr2_43963_6':continue
 g=groups[x['genome'],x['contig'],x['focal_index']]
 i=int(x['offset'])
 assert i not in g and i==int(x['index'])-int(x['focal_index'])
 g[i]=x
counts=C.Counter(m for m,c,i in groups)
refs=C.defaultdict(set)
for (m,c,i),t in groups.items():
 g=orient(t)
 if call(g)=='exact':refs[g[1]['family']].add(m)
assert len(groups)==208 and sum(call(orient(t))=='exact' for t in groups.values())==100
rows=[]
for (m,c,i),t in groups.items():
 g=orient(t);k=call(g);b=g.get(1,{})
 tx=tax[m];line=tx['canonical_gtdb_r232_classification'].split(';')
 hq=float(tx['checkm_completeness'])>=90 and float(tx['contamination'])<=5
 a=1 if k=='direct' else 2
 gap=max(int(g[j]['start']) for j in (0,1))-min(int(g[j]['end']) for j in (0,1))-1 if b else None
 rows.append(dict(genome=m,gene=g[0]['gene'],order=line[3],genus=line[5],kind=k,internal=-2 in g and a+1 in g,single=counts[m]==1,hq=hq,gap=gap,middle=b.get('pfam'),family=b.get('family'),shared=bool(refs.get(b.get('family'),set())-{m}),domains='|'.join(('!' if x['strand']!=g[0]['strand'] else '')+x['pfam'] if (x:=g.get(j)) else '?' for j in range(-1,4))))
with open(Path(__file__).with_name('calls.tsv'),'w') as f:
 w=csv.DictWriter(f,rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
print(len(counts),C.Counter(r['kind'] for r in rows))
print(C.Counter((r['kind'],r['internal'],r['shared']) for r in rows))
print(C.Counter(r['domains'] for r in rows if r['kind']!='exact').most_common(15))
print('direct gaps',[r['gap'] for r in rows if r['kind']=='direct'])
for high in (False,True):
 pairs=C.defaultdict(set)
 for r in rows:
  if r['single'] and r['internal'] and (not high or r['hq']) and r['genus'][3:] and (r['kind']=='exact' or r['kind']=='direct' and r['gap']<90):pairs[r['order'],r['genus']].add(r['kind'])
 print(high,C.Counter(tuple(sorted(x)) for x in pairs.values()),[p for p,x in pairs.items() if len(x)==2])
