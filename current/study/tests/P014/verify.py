import csv,collections,numpy as np
from pathlib import Path
root=Path('../../../analysis/revision/discovery/raw')
def table(f):return csv.DictReader(open(f),delimiter='\t')
libs=list(table(root/'PRJEB52014.tsv'))
q=[]
for times in (['0'],['55'],['3','6','12']):
 use=[l for l in libs if l['sample_alias'].split('_')[-1][1:-2] in times]
 assert len(use)==3*len(times)
 q.append(sum(np.load(root/'rna'/(l['run_accession']+'.npy')).astype('int64') for l in use))
v=list(table('triples.tsv'))
for i,j in ['AB','BD']:
 for phase in [0,1]:
  for side in (['all','up','down'] if phase==1 and i=='A' else ['all']):
   counts=collections.defaultdict(lambda:np.zeros(4))
   for row in v:
    if side in ['all',row['side']]:
     counts[row['genome']]+=[q[k][int(row[t])] for k in (phase,2) for t in (i,j)]
   terms={g:np.array([a*d,b*c])/max(1,a+b+c+d) for g,(a,b,c,d) in counts.items()}
   def ratio(pair):return pair[0]/pair[1]
   total=sum(terms.values())
   print(i+j,phase,side,ratio(total))
   if side!='all':
    loo=[(ratio(total-p),g) for g,p in terms.items()]
    print(min(loo),max(loo))
