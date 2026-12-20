# From P174 run python3 audit/check.py
import gzip,re,os
from collections import Counter
os.chdir(os.path.dirname(os.path.abspath(__file__))+'/..')
def fasta(f):
 d={}
 for entry in f.read().split('>')[1:]:
  header,*lines=entry.splitlines()
  q=header.split()[0]
  assert q not in d
  d[q]=(header,''.join(lines).removesuffix('*'))
 return d
members=fasta(gzip.open('members.gz','rt'))
order={r[0]:r[2] for r in [line.split('\t') for line in list(open('../P105/model.tsv'))[1:]]}
assert len(order)==3581
B=open('ids').readline().strip()
orig=set()
dom=set()
ids={}
for line in open('roster'):
 m,q,f,t=line.split()
 assert q not in ids and q.startswith(m+'::'), (m,q,m in order)
 ids[q]=m
 if B==f: orig.add(q)
 if 'SBP_bac_11' in t.split(',') and re.search(r';partial=00;',members[q][0]): dom.add(q)
assert ids.keys()==members.keys()
assert orig=={q for m,q,f in map(str.split,open('../P055/expected')) if f==B}
for fn,keys in [('ref',dom&orig),('search',dom-orig)]:
 assert {q:s for q,(_,s) in fasta(open(fn+'.fa')).items()}=={q:members[q][1] for q in keys}
pilot={l.split()[0] for l in open('../P173/replay.log') if '\t' in l}
def passed(fn):
 h=set()
 for line in open(fn+'.tsv'):
  q,t,*a=line.split()
  i,n,g,x,y=map(int,a)
  assert t in dom and t in orig and y==len(members[t][1])
  if fn=='search': assert q in dom and q not in orig and x==len(members[q][1])
  if i/n>=.7 and min((n-g)/x,(n-g)/y)>=.8: h.add(q)
 return h
a=passed('pilot')
assert a-orig==pilot and len(a)==9
positive,=a&orig
assert any(l.split()[:2]==[positive,positive] for l in open("pilot.tsv"))
assert set(fasta(open("pilot.fa")))==a|{"shuffle"}
assert Counter(fasta(open("pilot.fa"))["shuffle"][1])==Counter(members[positive][1])
assert list(fasta(open("search.fa")))[-1]==open("search.tsv").readlines()[-1].split()[0], "check search completion or terminal query without hits"
hits=passed('search')
assert pilot<=hits
with gzip.open('../../../analysis/sorting_draft/inputs/og_by_species.tsv.gz','rt') as table:
 assert set(map(ids.get,orig))==set(next(line for line in table if line.startswith(B+'\t')).split('\t')[2].strip().split(','))
print('counts: proteins, all species, eligible species')
old,allhits,control=[set(map(ids.get,k)) &order.keys() for k in (orig,hits,dom)]
new=allhits-old
print('all species added',len(set(map(ids.get,hits))-set(map(ids.get,orig))))
print('eligible expanded',len(old|allhits),'originals outside domain control',len(old-control))
print('clusters passing',len({f for m,q,f,t in map(str.split,open('roster')) if q in hits}))
shared=set(map(order.get,old))-{'missing',''}
joint=Counter(order[m] for m in new if order[m] in shared)
for label,k in [('old',orig),('ref',orig&dom),('other',dom-orig),('pass',hits),('domain',dom)]:print(label,len(k),len(set(map(ids.get,k))),len(set(map(ids.get,k))&order.keys()))
print('added',len(new),'shared',sum(joint.values()),len(joint),joint)
import csv
with open("flags.tsv") as f:
 rows=list(csv.DictReader(f,delimiter="\t"))
 assert len(rows)==len(order) and {r["mag"] for r in rows}==order.keys()
 for k,s in zip(("old","added","domain"),(old,new,control)):
  assert all(r[k]==str(r["mag"] in s) and r["order"]==order[r["mag"]] for r in rows)
 print("All species flags and orders matched")
if sum(joint.values())<30 or len(joint)<5: print('stop before geography');quit()
import pandas as pd,numpy as np
rng=np.random.default_rng(174)
data=pd.read_table('../P105/model.tsv',index_col=0)
assert data.groupby('stratum').order.nunique().max()==1
for d in [data,data[(data.completeness>=90)&(data.contamination<=5)]]:
 z=d[['completeness','contamination','size','km_all']].copy()
 for label,carriers in [('original',old),('expanded',old|new),('all_domain',old|control)]:
  z[label]=d.index.isin(carriers).astype(float)
  info=z.groupby(d.stratum)[label].transform('nunique')>1
  assert d.loc[info,'order'].nunique()>=10
 means=z.groupby(d.stratum).transform('mean')
 mat=(z-means).to_numpy()
 labels,idx=np.unique(d.order,return_inverse=True)
 p=np.full(len(labels),1/len(labels))
 weights=rng.multinomial(len(labels),p,size=2000)
 stats=[]
 for col in [4,5,6]:
  a=mat[:,[0,1,2,col]]
  y=mat[:,3]
  point=np.linalg.lstsq(a,y,rcond=None)[0][-1]
  assert abs(point-np.linalg.lstsq(np.c_[z.iloc[:,[0,1,2,col]].values,pd.get_dummies(d.stratum,dtype=float).values],z.km_all,rcond=None)[0][3])<1e-6
  # Residualize both marker and distance against weighted covariates.
  def slope(w):
   sw=np.sqrt(w[idx])
   x=a[:,:3]*sw[:,None]
   xy=np.c_[a[:,3],y]*sw[:,None]
   m,r=(xy-x@np.linalg.lstsq(x,xy,rcond=None)[0]).T
   return m@r/(m@m)
  stats.append(np.r_[point,[slope(w) for w in weights]])
 for label,v in zip(['original','expanded','all_domain','difference'],stats+[stats[1]-stats[0]]):
  print(len(z),label,v[0],np.percentile(v[1:],[2.5,97.5]))
