import csv, gzip, subprocess, itertools, collections, statistics
from fractions import Fraction as F
from Bio import SeqIO
from pathlib import Path
src=Path('../../P241')
def tab(f):return csv.DictReader(open(f),delimiter='\t')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in tab('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
meta={r['gene']:r for x in (-1,0,1) for r in tab('../../P046/%d.tsv'%x) if r['flag']=='False' and r['order']}
ali={r.id:str(r.seq).upper() for r in SeqIO.parse('../../P046/all.aln','fasta') if r.id in meta}
prof=collections.defaultdict(list)
for l in open(src/'pool.dom'):
 if l.startswith('#'):continue
 a=l.split()
 if a[0] in ali and 10*(1+int(a[16])-int(a[15]))>=7*int(a[5]):prof[a[0]].append((a[3],int(a[17]),int(a[18])))
ok={g for g,v in prof.items() if any(i=='FAD_binding_4' and j=='BBE' and b<c for i,a,b in v for j,c,d in v)}
rows=[s.split() for s in gzip.open(src/'candidates.gz','rt') if s.split()[0] in ok]
want={g for r in rows for g in r[:2]}
seq={}
with gzip.open(src/'members.gz','rt') as f:
 for h in f:
  s=next(f).strip()
  if h[1:].strip() in want:seq[h[1:].strip()]=s
pairs={g:n for g,n,_,__,gap,a,b in rows if g in seq and n in seq and int(a)==3*len(seq[g])+3 and int(b)==3*len(seq[n])+3}
assert all(ali[g].replace('-','')==seq[g] for g in pairs)
def scan(tag,genes):
 with open(tag+'.fa','w') as f:
  for g in sorted(genes):print('>'+pairs[g],seq[pairs[g]],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',tag+'.dom','../../P237/profile',tag+'.fa'],stdout=subprocess.DEVNULL,check=True)
 hits={a[0] for l in open(tag+'.dom') if not l.startswith('#') for a in [l.split()] if int(a[16])-int(a[15])>=63}
 return {g:pairs[g] in hits for g in genes}
ref=scan('single',[g for g in pairs if meta[g]['copies']=='1'])
ctrl={r['anchor']:r['hit']=='True' for r in tab('../../P239/pairs.tsv') if r['focal']=='True' and r['anchor'] in ref}
assert set(ctrl.values())=={False,True} and all(ref[g]==v for g,v in ctrl.items())
print('known controls',len(ctrl),'references',len(ref),sum(ref.values()),'queries',len(pairs)-len(ref))
cnt={g:collections.Counter(seq[g]) for g in pairs}
def ranks(g):return tax[meta[g]['genome']]
def closest(g):
 items=[]
 for r in ref:
  if meta[g]['order']==meta[r]['order']:continue
  x,y=len(seq[g]),len(seq[r])
  sites=[a==b for a,b in zip(ali[g],ali[r]) if '-' not in (a,b)]
  if 10*len(sites)<7*max(x,y) or 20*sum(sites)>=19*len(sites):continue
  dis=F(sum(abs(cnt[g][a]*y-cnt[r][a]*x) for a in 'ACDEFGHIKLMNPQRSTVWY'),x*y)+F(abs(x-y),max(x,y))
  pre=len(list(itertools.takewhile(lambda t:t[0]==t[1],zip(ranks(g),ranks(r)))))
  items.append((r,-F(sum(sites),len(sites)),dis,-pre))
 if len({ref[i[0]] for i in items})==2:return [min((v[j],v[0]) for v in items)[1] for j in [1,2,3]]
pred={g:t for g in sorted(pairs.keys()-ref.keys()) if (t:=closest(g))}
with open('nearest.tsv','w') as f:
 for g,t in pred.items():print(g,*t,sep='\t',file=f)
obs=scan('multiple',pred)
assert all(obs[r['focal']]==(r['A']=='True') for r in tab(src/'results.tsv') if r['focal'] in obs)
def stats(gs):
 return len(gs),len({meta[g]['genome'] for g in gs}),len({meta[g]['order'] for g in gs})
print('evaluable',stats(pred))
assert stats(pred)[1]>=30 and stats(pred)[2]>=10
for v in [True,False]:
 t=stats([g for g in pred if obs[g]==v]);print(v,t);assert t[1]>=10 and t[2]>=5
def recall(k,v,omit):
 d=collections.defaultdict(lambda:collections.defaultdict(list))
 for g,t in pred.items():
  o=meta[g]['order']
  if obs[g]==v and o!=omit:d[o][meta[g]['genome']].append(int(ref[t[k]]==v))
 return statistics.mean(statistics.mean(statistics.mean(z) for z in v.values()) for v in d.values())
def evaluate(o=None):
 z=[]
 for k in range(3):
  a,b=[recall(k,v,o) for v in [True,False]];z.append((a+b)/2)
  if not o:print(k,a,b,z[-1])
 return z[0],z[0]-max(.5,*z[1:])
print('accuracy gain',evaluate())
for col in zip(*(evaluate(o) for o in sorted({meta[g]['order'] for g in pred}))):print(min(col),max(col))
