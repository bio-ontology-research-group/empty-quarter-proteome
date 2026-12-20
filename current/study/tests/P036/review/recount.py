from Bio import AlignIO
from Bio.SeqIO.FastaIO import SimpleFastaParser
from collections import defaultdict, Counter
from decimal import Decimal
import gzip,csv
tax={}
for g,co,ct,cl in list(csv.reader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]:
 tax[g]=cl.split(';o__')[1].split(';')[0],Decimal(co)-5*Decimal(ct)
seq={}; candidates=defaultdict(list); fam={}; complete=set()
for desc,s in SimpleFastaParser(gzip.open('../members.gz','rt')):
 if not s:
  f=['M32','M33'][open('../ids').read().split().index(desc)]
  continue
 i=desc.split()[0];o,q=tax[i.split('::')[0]];fam[i]=f
 seq[i]=s.removesuffix('*')
 if ';partial=00;' in desc and set(seq[i])<=set('ACDEFGHIKLMNPQRSTVWY'):
  complete.add(i)
  if o:candidates[o,f].append((-q,i))
orders=sorted(o for o,f in candidates if f=='M32' and (o,'M33') in candidates)
selected={(o,f):min(candidates[o,f])[1] for o in orders for f in ('M32','M33')}
print('shared orders',len(orders))
def positions(path):
 a=AlignIO.read(path,'stockholm')
 ref=a.column_annotations['reference_annotation']
 cols=[k for k,x in enumerate(ref) if x=='x'][46:51]
 assert len(cols)==5
 sites={}
 for r in a:
  i,start=r.id.split('/');pp=r.letter_annotations['posterior_probability']
  if not set(pp[cols[k]] for k in [0,1,4])<=set('89*'): continue
  s=str(r.seq);segment=s[cols[0]:cols[-1]+1].replace('-','')
  if len(segment)!=5 or not segment.isupper():continue
  start=int(start)
  pos=start-1+len(s[:cols[0]].replace('-',''))
  source=seq[i[3:]][::-1] if i.startswith('rev') else seq[i]
  assert source[pos:pos+5]==segment
  sites[i,start]=(pos,segment)
 return sites
ex=positions('../allex.sto');ma=positions('../allmask.sto')
domains=defaultdict(list)
for l in open('../all.dom'):
 if l.startswith('#'):continue
 t=l.split();domains[t[0]].append(tuple(map(int,t[19:21])))
def mapped(i):
 d=sorted(domains[i])
 if len(d)!=2 or d[0][1]>=d[1][0]:return []
 keys=[(i,x) for x,y in d]
 if any(k not in ex or ex[k]!=ma.get(k) for k in keys):return []
 return [ex[k][1] for k in keys]
def loose(s):
 hits=[j for j in range(len(s)-4) if s[j:j+2]=='TS' and s[j+4]=='E']
 return bool(hits) and hits[-1]-hits[0]>=5
for f in ('M32','M33'):
 for label,group in [('all',seq),('complete',complete),('shared',selected.values())]:
  for rev in (False,True):
   ids=[i for i in group if fam[i]==f]
   a=[mapped(('rev' if rev else '')+i) for i in ids]
   count=sum(loose(seq[i][::-1] if rev else seq[i]) for i in ids)
   print(f,label,'rev' if rev else 'forward',len(ids),'mapped',sum(map(bool,a)),'exact',sum(sum(s.startswith('TS') and s.endswith('E') for s in pair)==2 for pair in a),'E',sum(sum(s.endswith('E') for s in pair)==2 for pair in a),'loose',count)
print('joint',sum(bool(mapped(selected[o,'M32']) and mapped(selected[o,'M33'])) for o in orders))
with open('selection.tsv','w') as w:
 for (o,f),i in selected.items():print(o,f,i,mapped(i),loose(seq[i]),sep='\t',file=w)
def exact(i):
 return sum(s.startswith('TS') and s.endswith('E') for s in mapped(i))==2
diff=[int(exact(selected[o,'M32']))-int(exact(selected[o,'M33'])) for o in orders]
leave=[(sum(diff)-d)/(len(diff)-1) for d in diff]
print('range',min(leave),max(leave))
calls={r['id']:r for r in csv.DictReader(open('../calls.tsv'),delimiter='\t')}
for i,s in seq.items():
 assert int(calls[i]['pick'])==(i in selected.values())
 assert bool(int(calls[i]['mapped']))==bool(mapped(i))
 assert bool(int(calls[i]['bound']))==loose(s)
 assert bool(int(calls[i]['match']))==exact(i)
print('validated',len(seq))
for f in ('M32','M33'):
 print('Post hoc repeat endings',f,Counter(''.join(x[-1] for x in mapped(i)) for (o,l),i in selected.items() if f==l))
