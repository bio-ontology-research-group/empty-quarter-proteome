from collections import defaultdict
import csv,gzip,sys
from statistics import mean
def dom(path):
 data=defaultdict(list)
 for row in open('../'+path):
  if row.startswith('#'):continue
  t=row.split()
  data[t[0]].append((t[4].split('.')[0],(int(t[16])-int(t[15])+1)/int(t[5]),int(t[17]),int(t[18])))
 return data
def arch(x):
 return {g for g,v in x.items() if any(a=='PF01565' and b>=.7 and A=='PF08031' and B>=.7 and d<C for a,b,c,d in v for A,B,C,D in v)}
if len(sys.argv)==1:
 cal=arch(dom('cal.dom'))
 p=list(csv.DictReader(open('../../P239/pairs.tsv'),delimiter='\t'))
 matched={r['bin'] for r in p if r['focal']=='False'}
 f={r['anchor']:r['hit']=='True' for r in p if r['bin'] in matched and r['focal']=='True'}
 print('calibration',len(f),sum(f.values()),len(cal&f.keys()),sum(f[g] for g in cal&f.keys()))
 print('pilot',sorted(arch(dom('pilot.dom'))))
 contig=defaultdict(dict)
 for l in gzip.open('../../P239/calls.gz','rt'):
  b,c,j,start,end,strand,gene,fam,*_=l.split('\t')
  contig[b,c][int(j)]=(int(start),int(end),strand,gene,fam)
 toy=set()
 for x in contig.values():
  for j,(a,b,s,i,f) in x.items():
   if not (1053<=b-a+1<=2103 and all(k in x for k in range(j-2,j+3))):continue
   c,d,t,h,z=x[j-1 if s=='+' else j+1]
   if s!=t:toy.add((i,h,f,z,str(max(c,a)-min(b,d)-1),str(b-a+1),str(d-c+1)))
 assert toy==set(tuple(l.split()) for l in open('../toy'))
 print('strand and gap checked',len(toy))
 sys.exit()
def binof(g):return g.partition('::')[0]
tax=dict(l.split() for l in open('../taxonomy'))
assert not tax.keys() & ({l.split()[0] for l in open('../../P046/ids')}|set(open('../../P239/bins').read().split()))
exclude=set(open('../exclude').read().split())
allhits=dom(sys.argv[1])
dual=arch(allhits)
wanted={binof(g) for g in dual}-exclude
size={}
with gzip.open('../members.gz','rt') as f:
 for h in f:
  g=h[1:].strip()
  s=next(f).strip()
  if binof(g) in wanted:
   assert g not in size and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
   size[g]=len(s),sum(s.count(k) for k in 'DEKR')
def similar(i,j):
 a,b=size[i]; c,d=size[j]
 return 4*abs(a-c)<=a and 20*abs(b*c-a*d)<=a*c
controls=defaultdict(list)
focus=[]
near={};fam={};gap={}
for l in gzip.open('../candidates.gz','rt'):
 g,h,y,z,x,a,b=l.split()
 if g not in size or h not in size:continue
 if int(a)!=3*(1+size[g][0]) or int(b)!=3*(1+size[h][0]):continue
 assert binof(g)==binof(h) and 350<=size[g][0]<=700 and g not in near
 assert abs(int(g.split('_')[-1])-int(h.split('_')[-1]))==1
 near[g]=h;fam[g]=y;gap[g]=int(x)
 if g in dual:focus.append(g)
 elif g not in allhits:controls[binof(g)].append(g)
matches={}
for g in focus:
 c=[i for i in controls[binof(g)] if abs(gap[g]-gap[i])<=100 and similar(g,i) and not {g,near[g]}&{i,near[i]}]
 if c:matches[g]=c
print('dual eligible, matched, distinct controls, comparisons',len(focus),len(matches),len(set(i for v in matches.values() for i in v)),sum(map(len,matches.values())))
nb=len(set(map(binof,matches)));no=len({tax[binof(g)] for g in matches})
print('bins orders',nb,no)
if len(sys.argv)<3:sys.exit()
assert nb>=30 and no>=10
H={g for g,v in dom(sys.argv[2]).items() if any(a=='PF01638' and b>=.7 for a,b,*_ in v)}
def estimate(diag=False,omit=None):
 bins=defaultdict(list); orders=defaultdict(list)
 def hit(g):return near[g] in H and fam[g]!=omit
 targets=set();pool=set()
 for g,c in matches.items():
  if diag:c=[i for i in c if similar(near[g],near[i])]
  if not c:continue
  targets.add(g);pool.update(c)
  bins[binof(g)].append(hit(g)-mean(map(hit,c)))
 for b,v in bins.items():orders[tax[b]].append(mean(v))
 vals=[mean(orders[k]) for k in sorted(orders)]
 if omit:return mean(vals)
 print('diagnostic',diag,'hits',sum(map(hit,targets)),len(targets),sum(map(hit,pool)),len(pool),'bins orders',len(bins),len(vals))
 print('overall even odd',mean(vals),mean(vals[::2]),mean(vals[1::2]))
 print('LOO',(sum(vals)-max(vals))/(len(vals)-1),(sum(vals)-min(vals))/(len(vals)-1))
 print('positive tied negative',sum(x>0 for x in vals),sum(x==0 for x in vals),sum(x<0 for x in vals))
 return {fam[g] for g in targets|pool if hit(g)}
families=estimate()
estimate(True)
om=[estimate(omit=x) for x in families]
if om:print('family omissions',len(om),min(om),max(om))
flags=set(open('../../../../analysis/revision/flags/mag_exclusion_union.txt').read().split())
print('flagged among matched bins',len(flags & set(map(binof,matches))))
our={(tax[binof(g)],binof(g),g,near[g],fam[g],i,near[i],fam[i],str(int(similar(near[g],near[i])))) for g,c in matches.items() for i in c}
their={tuple(x) for x in list(csv.reader(open('../matched.tsv'),delimiter='\t'))[1:]}
print('comparison records ours only, theirs only',len(our-their),len(their-our))
for row in our-their: print(row,size[row[2]],size[row[5]])
assert our==their
with open('../results.tsv') as f:
 rows=list(csv.DictReader(f,delimiter='\t'))
 assert len(rows)==len(our)
 assert all(r['a']==str(r['near'] in H) and r['c']==str(r['cn'] in H) for r in rows)
 print('all result rows checked',len(rows))
 print('families',len({fam[g] for g in matches}),len({fam[g] for g in matches if near[g] in H}))
