from pathlib import Path
import gzip, re, csv
from collections import defaultdict, Counter
from statistics import mean
p=Path(__file__).resolve().parents[2]/'P045'
b=p.parents[2]/'analysis'
tax={r[0]:r[-1].split(';')[3] for r in list(csv.reader(open(b/'sorting_draft/inputs/taxonomy_r232.tsv'), delimiter='\t'))[1:]}
bad=set((b/'revision/flags/mag_exclusion_union.txt').read_text().split())
ids=[s.split()[1] for s in open(p/'ids')]
f=set(ids)
assert len(f)==len(ids)
h={r[1] for r in map(str.split,open(p/'hits.tsv')) if float(r[2])>=40 and int(r[3])>=50}
ordered=[r['gene'] for r in csv.DictReader(open(p/'calls.tsv'),delimiter='\t') if r['m10']=='True']
assert f==set(ordered)
def window(s):
 starts=[m.start() for m in re.finditer('(?=C..C.{17}C..C)',s)]
 if len(starts)==1 and starts[0]+25<len(s):
  return s[starts[0]:starts[0]+26]
def match(w,wide=False):
 return w[15] in ('RK' if wide else 'R') and w[25] in ('KQR' if wide else 'KQ')
wt=window(''.join((p/'1TJL.fa').read_text().splitlines()[1:]))
assert match(wt) and not match(wt[:15]+'A'+wt[16:]) and not match(wt[:25]+'A')
d={}
status=Counter()
with gzip.open(p/'members.gz','rt') as file:
 for header in file:
  g=header.split()[0][1:]
  s=next(file).strip()
  assert header.startswith('>')
  if g not in f|h: continue
  assert g not in d
  w=window(s)
  part='partial=00;' not in header
  strange=bool(set(s)-set('ACDEFGHIKLMNPQRSTVWY'))
  status[g in f,part,strange,bool(w)]+=1
  if not part and not strange and w: assert "partial=00;" in header
  d[g]=None if part or strange else w
assert set(d)==f|h
print(status)
def genome(g):return g.split('::')[0]
def report(group):
 z=defaultdict(list)
 for g in group:
  if d[g]:z[genome(g)].append(d[g])
 print("unassigned proteins",sum(len(v) for k,v in z.items() if tax[k]=="o__"))
 for mode in ('strict','wide','baseline'):
  a=defaultdict(list)
  for k,v in z.items():
   if tax[k]=="o__": continue
   a[tax[k]].append(mean(w.count('R')*(w.count('K')+w.count('Q'))/462 if mode=='baseline' else match(w,mode=='wide') for w in v))
  rates=list(map(mean,a.values()))
  omit=[mean(rates[:i]+rates[i+1:]) for i in range(len(rates))] if len(a)>1 else [None]
  print(mode,len(group),sum(map(len,z.values())),sum(match(w,mode=='wide') for v in z.values() for w in v) if mode!='baseline' else '-',len(z),len(a),mean(rates) if rates else None,min(omit),max(omit))
primary=f-set(ordered[:10])
for x in [primary,f,{g for g in primary if genome(g) not in bad}]:
 report(x)
 report({g for g in h-f if genome(g) in {genome(i) for i in x if d[i]}})
