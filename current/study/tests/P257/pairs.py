from census import *
from collections import Counter,defaultdict
from pilot import run
def genome(j):return j.split('::')[0]
seq={};fam={};ok={};pos={}
for l in gzip.open('members.gz','rt'):
 if l.startswith('>'):
  if ' # ' not in l:k=l.strip()[1:]
  else:j,a,b,s,attrs=l[1:].split(' # ')
 else:
  assert j not in seq
  seq[j]=l.strip().rstrip('*');fam[j]=k
  pos[j]=(int(a),int(b),int(s))
  ok[j]='partial=00' in attrs and not set(seq[j])-set('ACDEFGHIKLMNPQRSTVWY')
nc=Counter((genome(j),k) for j,k in fam.items())
nf=Counter(map(genome,order))
for r in read(open('../P027/calls.tsv')):
 if r['f']=='M14':
  j=r['gene'];seq[j]=r['seq'];ok[j]=r['complete']=='1'
target={};exclude=set(old)
for (g,c,i),x in w.items():
 f=x['0'];u=x.get(off(f['strand']))
 if not u or not both(u['pfam']):continue
 exclude.add(g)
 j=u['gene'];h=f['gene']
 assert fam[j]==u['family'] and pos[j]==(int(u['start']),int(u['end']),-int(off(u['strand'])))
 print('case',g,order[h],g in old,nf[g],nc[g,fam[j]],ok[j],ok[h])
 if g not in old and nf[g]==nc[g,fam[j]]==1 and ok[j] and ok[h] and u['strand']==f['strand']:target[j]=h
print('eligible',len(target),len(set(order[h] for h in target.values())))
assert len(set(order[h] for h in target.values()))>=5
pool=defaultdict(set)
for r in read(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 j=r['gene']
 if r['genome'] not in exclude and r['pfam'] in ('Epimerase','VKOR') and j in fam and ok[j] and 840<=int(r['end'])-int(r['start'])<=1350:pool[r['pfam']].add(j)
print('pool',[(k,len(v)) for k,v in pool.items()])
def distance(j,q):
 a,b=seq[j],seq[q]
 return abs(len(b)/len(a)-1)+sum(abs(a.count(z)/len(a)-b.count(z)/len(b)) for z in set(a+b))
panel=set(target)|set(target.values())
for j in target:
 for label in ('Epimerase','VKOR'):
  if not pool[label]:continue
  d,q=min((distance(j,q),q) for q in pool[label])
  print('match',j,label,q,len(seq[j]),len(seq[q]),round(d,3));panel.add(q)
with open('query.fa','w') as out:
 for j in sorted(panel):out.write('>'+j+'\n'+seq[j]+'\n>rev_'+j+'\n'+seq[j][::-1]+'\n')
hits=defaultdict(list)
for t in run('query.fa','domains'):
 j=t[0];cov=(int(t[16])-int(t[15])+1)/int(t[5])
 hits[j].append((t[3],cov,int(t[17]),int(t[18])))
def dual(j):return any(a!=b and min(c,d)>=.7 and y<z for a,c,x,y in hits[j] for b,d,z,v in hits[j])
print('negative',sum(bool(hits['rev_'+j]) for j in panel),len(panel))
for j in sorted(panel):print('hit',j,dual(j),hits[j])
for j,h in target.items():print('pair',order[h],j,h,dual(j),hits[j],hits[h])
