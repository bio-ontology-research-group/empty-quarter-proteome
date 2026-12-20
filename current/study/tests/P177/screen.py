import pandas as pd,gzip,re,sys,collections
s=pd.read_csv('../P176/sites.csv')
def score(k):
 return int(k in ('ko:K01738','ko:K12339'))
assert [score(k) for k in ['ko:K01738','ko:K12339','ko:K01738,ko:K00001','ko:K06890']]==[1,1,0,0]
pilot='pilot' in sys.argv
if pilot:s=s[s.focal==0].iloc[:1]
ids=set(s.f); genomes=set(s.g)
bg=collections.Counter();n=collections.Counter();d={}
for l in gzip.open('../P055/bins.gz','rt'):
 g=l.split('\t',1)[0]
 if g not in genomes:continue
 r=l.rstrip('\n').split('\t'); k=r[13]
 bg[g]+=score(k);n[g]+=1
 if r[6] in ids:
  assert r[6] not in d
  d[r[6]]=dict(ko=k,product=r[10],pf=r[14],bp=int(r[4])-int(r[3])+1,hit=score(k),known=int(bool(re.fullmatch('ko:K[0-9]{5}',k))),broad=int(bool(re.search('cysteine synthase|acetylserine sulfhydrylase|PALP|K01738|K12339',str(r[10:]),re.I))))
  if pilot:
   print(r);assert k=='ko:K06890' and not score(k);quit()
assert not pilot and ids==d.keys()
s=s.join(pd.DataFrame(d).T,on='f')
s['bg']=s.g.map(bg)/s.g.map(n)
s.to_csv('calls.csv',index=False)
print(s.groupby('focal')[['hit','known','broad','bg','same']].sum(),len(bg),min(bg.values()),sum(bg.values()),sum(n.values()))
print(s.loc[(s.hit+s.broad)>0,['order','focal','ko','product','pf','bp','same']].to_string(index=False))
p=s.set_index(['order','g','focal']).unstack().astype({}) 
assert len(p)==80 and not p.hit.isna().any().any()
for name,mask in [('all',p.bp[0]>0),('known',p.known.min(axis=1)==1),('same',p.same.min(axis=1)==1),('HQ',p.hq[0]),('length',p.bp.max(axis=1)<=1.25*p.bp.min(axis=1))]:
 a=p[mask].hit.astype(float).groupby(level=0).mean()
 v=a[1]-a[0];j=(v.sum()-v)/(len(v)-1)
 print(name,mask.sum(),len(v),(a[1]>0).sum(),a.mean().tolist(),v.mean(),j.min(),j.max())
