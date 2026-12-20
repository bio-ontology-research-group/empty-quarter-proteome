from collections import defaultdict, Counter
from pathlib import Path
import csv, sys
print(sys.version)
src=Path('../../../../analysis/sorting_draft/inputs')
def read(p):return csv.DictReader(open(p),delimiter='\t')
def mixed(genes):return set(x=='near' for x in genes)=={True, False}
assert not mixed(['near','near']) and not mixed(['away','unknown'])
windows=defaultdict(dict)
for r in read('../../P040/windows'):
 key=r['genome'],r['contig'],r['focal_index']
 j=int(r['offset'])
 assert j not in windows[key]
 windows[key][j]=(r['strand'],r['ko'].split(','))
called=Counter(g for (g,*_),v in windows.items() if 'ko:K06720' in v[0][1])
D={r['genome'] for r in read('../../P041/counts.tsv') if int(r['d'])>0}
status={}
for (g,t,k),v in windows.items():
 if called[g]!=1 or 'ko:K06720' not in v[0][1] or set(v)!=set(range(-5,6)):continue
 s=v[0][0]
 step=1 if s=='-' else -1
 if any(v[h*step][0]!=s or ko not in v[h*step][1] for h,ko in [(1,'ko:K00836'),(2,'ko:K06718')]):continue
 near=any('ko:K10674' in codes for j,(_,codes) in v.items() if j!=0)
 if near:assert g in D
 if not status:assert g=='11PRr3__single_SemiBin_20' and near
 status[g]='near' if near else 'away' if g in D else 'unknown'
print(Counter(status.values()))
bad=set((src/'excl_pass90.txt').read_text().split())
tax={}; species=defaultdict(list)
for r in read(src/'taxonomy_r232.tsv'):
 g=r['genome']
 assert g not in tax
 f,u,s=r['canonical_gtdb_r232_classification'].split(';')[4:7]
 tax[g]=(f,u,s)
 if s!='s__' and g in status:species[s].append(g)
print('repeated',[(s,q) for s,q in species.items() if len(q)>1])
discordant={g for q in species.values() if len(set(status[i] for i in q))>1 for g in q}
for quality in [True,False]:
 groups=defaultdict(list)
 for g,x in status.items():
  f,u,s=tax[g]
  if g in discordant or quality and g in bad or u=='g__' or f=='f__':continue
  groups[f,u].append(x)
 m=[k for k,q in groups.items() if mixed(q)]
 print('quality filter',quality,'n',Counter(a for q in groups.values() for a in q),'genera',len(groups),'mixed',len(m),'families',len(set(f for f,u in m)))
 for k in m:print(k,Counter(groups[k]))
