import gzip,csv,numpy as np
from collections import Counter,defaultdict
from pathlib import Path
s=Path('../../../../analysis/sorting_draft')
calls=list(csv.DictReader(open('../../P044/calls.tsv'),delimiter='\t'))
M={r['gene'] for r in calls}
carrier=Counter(r['genome'] for r in calls)
T={r[0]:r[1:] for r in list(csv.reader(open(s/'inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
F=open('../../P044/ids').read().strip()
rows=list(csv.reader(gzip.open('../genes.gz','rt'),delimiter='\t'))
D={tuple(r[:6]):r[6] for r in rows if r[7]==F}
assert set(D.values())==M and len(D)==64
with gzip.open(s/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as h:
 assert D=={tuple(r[1:3]+r[5:9]):r[9] for r in csv.reader(h,delimiter='\t') if r[0]==F and r[4]=='0'}
def events(rows):
 p={(r[0],r[1],int(r[2]),r[5]):r for r in rows}
 assert len(p)==len(rows)
 ans=defaultdict(set)
 for (g,c,i,d),r in p.items():
  if 'ko:K00404' in r[13].split(',') and r[6] not in M:
   ans['N'].add(g)
   for step,k in ((1,'NO'),(-1,'ON')):
    a=p.get((g,c,i+step*(1 if d=='+' else -1),d))
    if a and a[6] in M and step==1:ans['NM'].add(g)
    if a and a[6] not in M and 'ko:K00405' in a[13].split(','):ans[k].add(g)
 return ans
for strand,j in [('+',2),('-',0),('+',3)]:
 toy=[['g','c',i,0,0,strand,'x']+['']*6+['ko:K0040'+str(k)] for i,k in [(1,4),(j,5)]]
 assert bool(events(toy)['NO'])==(j!=3)
E=events(rows)
print('outside',len(E['NO']-carrier.keys()))
assert len(E['NO']-carrier.keys())>=100
A={r['genome']:r for r in calls if r['partial']=='00' and carrier[r['genome']]==1}
for label,G in [('all',carrier),('main',A),('hq',[g for g in A if float(T[g][0])>=90 and float(T[g][1])<=5]),('ranked',[g for g in A if A[g]['context']=='ranked'])]:
 B=defaultdict(list)
 for g in G:B[T[g][2].split(';')[3]].append(int(g in E['NO']))
 assert 'o__' not in B
 x=np.array([np.mean(B[o]) for o in sorted(B)])
 print(label,len(G),{k:len(set(G)&E[k]) for k in ('N','NO','ON','NM')},len(x),x.mean(),np.quantile(np.random.default_rng(62).choice(x,(20000,len(x))).mean(1),[.025,.975]),(x.sum()-x.max())/(len(x)-1))
 if label=='main':print(B)
strict=events([r for r in rows if ',' not in r[13]])
print('unambiguous pair',len(strict['NO']&A.keys()))
mcontigs={r[1] for r in rows if r[6] in M and r[0] in A}
print('same contig',len(events([r for r in rows if r[1] in mcontigs])['NO']&A.keys()))
