import sys
sys.path.insert(0,'../P013')
from prepare import *
ct,start,end=t.ct.values,t.start.values,t.end.values
strand=np.empty(len(t),int)
coords={}
for f in (r/'raw/mags').glob('*.gff'):
 for line in open(f):
  if line.startswith('#'):continue
  k,_,_,a,b,_,s,*_=line.split()
  coords[k,int(a)-1,int(b)]=1 if s=='+' else -1
for i,k in enumerate(zip(ct,start,end)):strand[i]=coords[k]
assert len(coords)==len(t)
def orientation(a,b,s):return 'up' if (b-a)*s<0 else 'down'
assert orientation(1,2,-1)==orientation(2,1,1)=='up'
assert orientation(1,2,1)=='down'
assert (np.diff(start)[ct[1:]==ct[:-1]]>0).all()
ok=(t.full.values==1)&(t.hasX.values==0)&(t.hydro.values==0)
g=t.ct.str.split(':').str[0].values
X=np.c_[np.log(t.length)/.2,t.gc/.04]
near=set()
for a in np.flatnonzero(t.hydro):
 for b in (a-1,a+1):
  if 0<=b<len(t) and ct[a]==ct[b]:near.add(b)
pool={k:np.setdiff1d(np.flatnonzero(ok&(g==k)),list(near)) for k in set(g)}
used=set();rows=[]
for a in sorted(p[:,0]):
 opts=[]
 for b in (a-1,a+1):
  if not 0<=b<len(t) or ct[a]!=ct[b] or strand[a]!=strand[b] or not ok[b] or b in used:continue
  gap=start[max(a,b)]-end[min(a,b)]
  if 0<=gap<=100:opts.append((gap,b))
 if not opts:continue
 gap,b=min(opts)
 u=pool[g[a]]
 u=u[(ct[u]!=ct[a])|(start[u]-end[a]>10000)|(start[a]-end[u]>10000)]
 z=np.round(((X[u]-X[b])**2).sum(1),12)
 d=next((u[j] for j in np.argsort(z,kind='stable') if z[j]<=2.25 and u[j] not in used),None)
 if d is None:continue
 used.update([b,d])
 rows.append([a,b,d,g[a],orientation(a,b,strand[a]),gap])
v=pd.DataFrame(rows,columns='A B D genome side gap'.split())
print(v.head(),len(v),v.genome.nunique(),v.side.value_counts())
assert len(v)>=250 and v.genome.nunique()>=40
v.to_csv('triples.tsv',sep='\t',index=False)
ix={ids[i]:i for i in v[['A','B','D']].values.flatten()}
assert len(ix)==3*len(v)
with open('final.fa','w') as f:
 for a in SeqIO.parse('../P008/ng.fa','fasta'):
  if a.id in ix:
   i=ix.pop(a.id)
   assert len(a.seq)==t.length[i]
   print('>'+str(i),a.seq,sep='\n',file=f)
assert not ix
