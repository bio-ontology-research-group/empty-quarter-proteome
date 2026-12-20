import csv,math,statistics as st,collections,random
from pathlib import Path
p=Path('../../../analysis/sorting_draft/inputs')
def read(f):return csv.DictReader(open(f),delimiter='\t')
def db(k):return {r['mag']:r for r in read(p/(k+'.tsv'))}
q=db('q4_species_pref');g=db('genome_traits')
skip=set(open(p/'excl_pass90.txt').read().split()+open(p/'excluded_genomes.txt').read().split())
allc=set(open('../P041/ids').read().split())
abc={list(r.values())[0] for r in read('../P105/bins.tsv') if min(int(r[k]) for k in 'ABC')}
def dist(i,j):
 a,b=g[i],g[j]
 return sum(abs(float(a[k])-float(b[k]))/s for k,s in [('gc_pct',10),('completeness',10),('contamination',5)])+abs(math.log(float(a['size_bp'])/float(b['size_bp'])))+abs(math.log(float(q[i]['prev'])/float(q[j]['prev'])))
def pos(i,z):
 if int(q[i]['km_'+z+'_nsite'])>=10:return float(q[i]['km_'+z])
for label,c in [('ABC',abc),('M05',allc)]:
 groups=collections.defaultdict(list)
 for r in read(p/'taxonomy_r232.tsv'):
  i=r['genome'];f,t=r['canonical_gtdb_r232_classification'].split(';')[4:6]
  if i not in skip and i in q and pos(i,'all')!=None and len(t)>3 and len(f)>3:groups[f,t].append(i)
 found={};blocks=collections.defaultdict(list);cont=[]
 for (f,t),v in sorted(groups.items()):
  opts=sorted((dist(i,j),i,j) for i in v if i in c for j in v if j not in allc)
  if not opts:continue
  if not found:print(t,opts[:3])
  _,i,j=opts[0]
  y={z:pos(i,z)-pos(j,z) for z in ['all','odd','even'] if None not in [pos(i,z),pos(j,z)]}
  found[i,j]=y;blocks[f].append(y['all']);cont.append(float(g[i]['contamination'])-float(g[j]['contamination']))
 data=list(read(label+'.tsv'))
 assert set(found)=={(r['carrier'],r['control']) for r in data}
 for r in data:
  for z,x in found[r['carrier'],r['control']].items():assert math.isclose(x,float(r[z]),abs_tol=1e-8)
 print(label,len(blocks),st.mean(cont))
 for z in ['all','odd','even']:
  a=[y[z] for y in found.values() if z in y];print(z,len(a),st.median(a))
 if label=='ABC':
  common=[y for y in found.values() if len(y)==3]
  print('intersection',len(common),[st.median(y[z] for y in common) for z in ['all','odd','even']])
  random.seed(107);b=list(blocks.values())
  print(st.quantiles([st.median(sum(random.choices(b,k=len(b)),[])) for _ in range(20000)],n=40)[::38])
