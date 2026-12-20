import csv, collections, pathlib,sys
D=pathlib.Path('../../../../analysis/sorting_draft/inputs')
def table(f,k):
 with open(D/(f+'.tsv')) as src:
  return {r[k]:r for r in csv.DictReader(src,delimiter='\t')}
T=table('taxonomy_r232','genome')
Q=table('genome_traits','mag')
def count(rows,thin):
 families=collections.defaultdict(dict)
 for o,f,g,c,b,i in sorted(rows):
  families[o,f].setdefault(g if thin else i,i)
 return {k:list(v.values()) for k,v in families.items() if len(v)>=3}
assert not count([('o','f','a',0,0,i) for i in range(3)],True)
assert count([('o','f',i,0,0,i) for i in range(3)],True)
data=[]; seen=set()
for o,x,y,s,t in csv.reader(open('../../P160/control.tsv'),delimiter='\t'):
 i=x.split('::')[0]
 assert i not in seen and y.startswith(i+'::')
 seen.add(i)
 a,f,g=T[i]['canonical_gtdb_r232_classification'].split(';')[3:6]
 assert a==o
 c,b=[float(Q[i][k]) for k in ('completeness','contamination')]
 if len(seen)==1: print('first',i,a,f,g,c,b,len(s),len(t))
 if c>=90 and b<=5 and min(map(len,(a,f,g)))>3 and min(len(s),len(t))>=200:data.append((o,f,g,-c,b,i))
print(sys.version,'pairs',len(seen),'eligible',len(data),'distinct genera',len({r[:3] for r in data}))
for thin in (True,False):
 z=count(data,thin)
 print('thin',thin,'orders',len({k[0] for k in z}),'families',len(z),'genomes',sum(map(len,z.values())))
 with open('thin'+str(thin)+'.tsv','w') as dst:
  for (o,f),ids in z.items():
   for i in ids: print(o,f,i,sep='\t',file=dst)
