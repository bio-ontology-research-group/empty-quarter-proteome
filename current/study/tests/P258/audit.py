import gzip,statistics as st
from collections import Counter,defaultdict
from pilot import run
seq={};strand={};good={}
with gzip.open('members.gz','rt') as f,open('panel.fa','w') as w:
 for h in f:
  if ' # ' not in h:continue
  k,_,_,x,y=h[1:].split(' # ')
  strand[k]=x
  s=seq[k]=next(f).strip()
  good[k]='partial=00' in y and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
  w.write(f'>{k}\n{s}\n>rev{k}\n{s[::-1]}\n')
assert set(seq)==set(open('ids_all').read().split())
hits={(a[0],a[3]) for a in run('panel.fa','domains')}
def frac(k):return sum(c in 'AILMFWVY' for c in seq[k])/len(seq[k])
R={}; C=defaultdict(list)
with open('calls.tsv','w') as w:
 print('group gene upstream order family label same intact spw vkor reversed pair matched strict'.replace(' ','\t'),file=w)
 for name in ['rows','controls']:
  cnt=Counter()
  for line in open('../P254/'+name+'.tsv'):
   i,o,b,u,f,d,_,status,label=line.rstrip().split('\t')
   if status!='test':continue
   g=i.split('::')[0]
   assert strand[i]==b and strand[u]==d and u.split('::')[0]==g
   same=b==d
   intact=good[i] and good[u]
   sp=(i,'SPW') in hits
   vk=(u,'VKOR') in hits
   rev=('rev'+u,'VKOR') in hits
   pair=intact and same and sp and vk
   match=strict=False
   if name=='rows':R[g]=(i,o,f,pair,intact)
   else:
    j,o,_,_,ok=R[g]
    match=good[j] and (j,'SPW') in hits and good[i] and sp and .8<=len(seq[i])/len(seq[j])<=1.25 and abs(frac(i)-frac(j))<=.10
    strict=match and ok and intact
    C[g].append((pair,not intact,match,strict))
   cnt[label,same,intact,sp,vk,rev]+=1
   print(name,i,u,o,f,label,*map(int,[same,intact,sp,vk,rev,pair,match,strict]),sep='\t',file=w)
  print(name,cnt)
def report(rows):
 groups=defaultdict(list)
 for order,val in rows:groups[order].append(val)
 z=list(map(st.mean,groups.values()))
 loo=[st.mean(z[:i]+z[i+1:]) for i in range(len(z))]
 print(len(rows),sum(v for o,v in rows),len(z),sum(x>0 for x in z),st.mean(z),min(loo),max(loo))
for exclude in [False,True]:
 report([(o,p) for i,o,f,p,_ in R.values() if not(exclude and f.startswith('F31Dr2__'))])
print(Counter(f for i,o,f,p,_ in R.values() if p))
for mode in ['all','adverse','matched','strict']:
 out=[];n=0;pos=0
 for g,rr in C.items():
  controls=[p or (mode=='adverse' and bad) for p,bad,m,t in rr if dict(all=True,adverse=True,matched=m,strict=t)[mode]]
  if controls:
   n+=len(controls);pos+=R[g][3]
   out.append((R[g][1],R[g][3]-st.mean(controls)))
 print(mode,n,pos);report(out)
