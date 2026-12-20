from collections import Counter,defaultdict
import re,csv,numpy as np
from pathlib import Path
r=Path('../../../analysis/revision/discovery')
queries={int(l[1:]) for l in open('final.fa') if l.startswith('>')}
labels=set()
seen=set()
for line in open('final.tsv'):
 i,_,_,_,_,e,title=line.rstrip().split('\t')
 i=int(i)
 assert i in queries-seen and float(e)<=.0001
 seen.add(i)
 name=title.split(' [')[0]
 if re.search(r'\b(?:30S|50S) ribosomal protein (?:u|b)?(?:L|S)[0-9]+[a-zA-Z]?\b',title) and not re.search('transferase|modif|assembly|acetylase|kinase|protease',name,re.I):labels.add(i)
v=list(csv.DictReader(open('triples.tsv'),delimiter='\t'))
assert queries=={int(t[k]) for t in v for k in 'ABD'}
print(len(queries),len(seen),len(labels))
v=[t for t in v if not labels.intersection(int(t[k]) for k in 'ABD')]
print(len(v),len(set(t['genome'] for t in v)))
lib=list(csv.DictReader(open(r/'raw/PRJEB52014.tsv'),delimiter='\t'))
def pool(times):
 return sum(np.load(r/'raw/rna'/(t['run_accession']+'.npy')).astype(float) for t in lib if float(t['sample_alias'][9:-2]) in times)
for phase in (0,55):
 y=pool([phase]);mid=pool([3,6,12])
 for role in ('AB','BD'):
  z=defaultdict(lambda:np.zeros(4))
  for t in v:z[t['genome']]+=[w[int(t[k])] for w in (y,mid) for k in role]
  num=den=0
  for a,b,c,d in z.values():
   if a+b+c+d:
    num+=a*d/(a+b+c+d)
    den+=b*c/(a+b+c+d)
  print(phase,role,num/den)
