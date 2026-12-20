from pathlib import Path
import subprocess,csv,sys
from itertools import product
from collections import defaultdict
from statistics import mean
from Bio import SeqIO
def read(n):return csv.DictReader(open(n),delimiter='\t')
panel={r['gene']:r for r in read('../../P243/panel.tsv')}
refs={g for g,r in panel.items() if r['copies']=='1'}
qs=set(panel)-refs
choices=[{r['gene']:r for r in read(f)} for f in ['../../P243/pred.tsv','../../P245/choices.tsv']]
assert all(set(d)==qs for d in choices) and len(qs)==111
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in read('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
align={r.id:str(r.seq).upper() for r in SeqIO.parse('../../P046/all.aln','fasta')}
lens=defaultdict(int)
for tag in ['train','test']:
 subprocess.run(['hmmsearch','--cut_ga','--cpu','1','--domtblout',tag+'.dom','../../P237/profile','../../P243/'+tag+'.fa'],stdout=subprocess.DEVNULL,check=True)
 for line in open(tag+'.dom'):
  if line.startswith('#'):continue
  t=line.split()
  lens[t[0]]=max(lens[t[0]],int(t[16])-int(t[15])+1)
def score(H,d,omit=None):
 def recall(status,method):
  bins=defaultdict(list)
  for g in sorted(qs):
   r=panel[g]
   if r['order']==omit or (g in H)!=status:continue
   bins[r['order'],r['genome']].append((method!='u' and d[g][method] in H)==status)
  orders=defaultdict(list)
  for (o,b),a in bins.items():orders[o].append(mean(a))
  return mean(map(mean,orders.values()))
 sn,sp=[recall(i,'s') for i in [True,False]]
 s,c,t,u=[mean([recall(True,m),recall(False,m)]) for m in 'sctu']
 assert u==.5
 return sn,sp,s,c,t,s-c,s-t
strict={g for g,r in panel.items() if lens[r['near']]>=64}
assert (len(strict&refs),len(strict&qs))==(57,53)
for lim in [64,1]:
 H={g for g,r in panel.items() if lens[r['near']]>=lim}
 print(lim,len(H&refs),len(H&qs))
 for group in [qs-H,qs&H]:
  b=len({panel[g]['genome'] for g in group})
  o=len({panel[g]['order'] for g in group})
  print('bins orders',b,o)
  assert b>=10 and o>=5
 for d in choices:
  v=score(H,d)
  print('pos neg s c t s-c s-t',v)
  print('changed predictions',*[sum((r[m] in H)!=(r[m] in strict) for r in d.values()) for m in 'sct'])
  if d is choices[0]:
   if lim==64:assert round(v[2],6)==.822538
   loo=[score(H,d,o) for o in sorted({panel[g]['order'] for g in qs})]
   print('loo',[(min(x),max(x)) for x in zip(*loo)])
 named={g for g in refs if all(x[3:] not in ('','NA') for x in tax[panel[g]['genome']][3:5])}
 def f(g):return tax[panel[g]['genome']][4]
 pairs=[(g,j) for g,j in product(sorted(named&H),sorted(named-H)) if f(g)==f(j)]
 print('pairs, mixed families, species',len(pairs),len({f(g) for g,j in pairs}),len(set(sum(pairs,()))))
 for g,j in pairs:
  a,b=align[g],align[j]
  n=sum('-' not in p for p in zip(a,b))
  k=sum(i==l!='-' for i,l in zip(a,b))
  if n*10>=7*max(len(z.replace('-','')) for z in (a,b)) and k*10>=7*n:
   print('close',g,j,k/n,lens[panel[j]['near']])
   if lim==64:assert lens[panel[j]['near']]==51
