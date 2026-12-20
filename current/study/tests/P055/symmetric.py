# From tests/P055 run python3 review/check.py > review/results
from collections import defaultdict, Counter
from statistics import mean
import gzip
src='../../../analysis/sorting_draft/'
B='F34PRr2__single_SemiBin_35_sub::F34PRr2_654391_2'
P='V13PRr1__single_SemiBin_60::V13PRr1_353643_46'
tax={}
for line in list(open(src+'inputs/taxonomy_r232.tsv'))[1:]:
 g,q,c,t=line.strip().split('\t')
 tax[g]=(t.split(';')[3][3:],float(q)>=90 and float(c)<=5)
want=defaultdict(set)
for line in gzip.open(src+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if line.startswith((B,P)):
  r=line.split('\t')
  if r[4]=='0':
   assert r[10]==r[0]
   want[r[1]].add((r[9],r[10]))
co={g for g,v in want.items() if len(set(f for _,f in v))==2}
assert co==set(open('genomes').read().split())
print('carriers',*[sum(any(f==x for _,f in v) for v in want.values()) for x in (B,P)],len(co))
pos=defaultdict(dict)
foc=defaultdict(set)
def nxt(k,s):
 return k[0], k[1]+(1 if s=='+' else -1)
assert nxt(('a',2),'-')==('a',1)!=nxt(('a',2),'+')
for l in gzip.open('bins.gz','rt'):
 r=l.rstrip('\n').split('\t')
 g,ct,i,a,z,s,id,f=r[:8]
 k=(ct,int(i))
 assert k not in pos[g] and s in ('+','-')
 pf=r[14].split(',')
 pos[g][k]=(s,f==B,f==P,'SBP_bac_11' in pf,'BPD_transp_1' in pf,int(z)-int(a)+1,r[13] if r[13]!='-' else '')
 if f in (B,P): foc[g].add((id,f))
assert set(pos)==co and all(foc[g]==want[g] for g in co)
rows=defaultdict(lambda:defaultdict(list))
stats=Counter()
for g,d in sorted(pos.items()):
 o,hq=tax[g]
 b,p,u,v=([k for k,r in d.items() if r[j] and (j<3 or not r[j-2])] for j in range(1,5))
 def follow(k,targets):
  n=nxt(k,d[k][0])
  return int(n in targets and d[n][0]==d[k][0])
 stats['any_pair']+=any(follow(k,p) for k in b)
 stats['all_opp']+=bool(u and v)
 if len(b)!=1 or len(p)!=1: continue
 stats['single']+=1
 x,y=b[0],p[0]
 a=follow(x,p)
 stats['single_pair']+=a
 if not u or not v or not o: continue
 stats['eligible']+=1
 stats['pair']+=a
 stats['reverse']+=follow(y,b)
 stats['any']+=follow(x,p+v)
 stats['ctrl']+=len(u)
 stats['ctrl_hit']+=sum(follow(k,v) for k in u)
 stats['missing']+=sum(nxt(k,d[k][0]) not in d for k in u)
 if d[x][3] and d[y][4]: rows['symmetric'][o].append((a,mean(follow(k,v) for k in u),a-mean(follow(k,v) for k in u)))
 for group,ks in [('main',u),('hq',u if hq else []),('length',[k for k in u if 5*abs(d[x][5]-d[k][5])<=d[x][5]]),('ko',[k for k in u if d[x][6] and d[x][6]==d[k][6]])]:
  if not ks:continue
  t=mean(follow(k,v) for k in ks)
  m=mean(nxt(k,d[k][0]) not in d for k in ks)
  rows[group][o].append((a,t,a-t,a-t-m,follow(y,b),follow(x,p+v)))
print(stats)
for group,orders in rows.items():
 vals=[]
 for o,rs in sorted(orders.items()):
  vals.append(list(map(mean,zip(*rs))))
  if group=='main':print(o,len(rs),*vals[-1])
 print(group,sum(map(len,orders.values())),len(orders),*map(mean,zip(*vals)))
 dif=[v[2] for v in vals]
 loo=[(sum(dif)-x)/(len(dif)-1) for x in dif] or [0]
 print('range',min(dif),max(dif),'loo',min(loo),max(loo))
