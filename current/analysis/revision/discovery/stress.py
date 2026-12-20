exec(open('expression.py').read().split('pairs=[]')[0])
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils.ProtParamData import kd
import glob
data=[]
with open('raw/matched.faa','w') as w:
 for f in sorted(glob.glob('raw/mags/*.faa')):
  for h,s in SimpleFastaParser(open(f)):
   i=len(data);s=s.rstrip('*')
   data.append((h.split()[0].rsplit('_',1)[0],len(s),sum(kd.get(a,0) for a in s)/len(s),s.count('G')/len(s)))
   if data[-1][2]<=-1 and data[-1][3]>=.06 and 'partial=00' in h:print('>'+str(i),s,sep='\n',file=w)
d=pd.DataFrame(data,columns=['ct','length','gravy','gly'])
assert (d.ct==t.ct).all() and (d.length==t.length).all()
assert ((d.gravy.le(-1)&d.gly.ge(.06))==t.hydro).all()
t[['gravy','gly']]=d[['gravy','gly']]
t['total']=Y.sum(1)
v=t[(t.full==1)&(t.hasX==0)]
top=v.query('hydro==1').nlargest(12,'total')
print(top[['mag','length','total']])
rng=np.random.default_rng(535)
rows=[]
hits=set(pd.read_table('results/hits.tsv',header=None,usecols=[0])[0]) if __import__('os').path.isfile('results/hits.tsv') and __import__('os').path.getsize('results/hits.tsv') else set()
for label,controls in [('all',v.hydro==0),('no12',v.hydro==0),('noTopGenome',v.hydro==0),('hydrophilic',(v.gravy<=-1)&(v.gly<.06)),('glycine',(v.gly>=.06)&(v.gravy>-1)),('short',v.hydro==0),('narrow',v.hydro==0),('nohit',v.hydro==0)]:
 pairs=[]
 for mag,b in v.groupby('mag'):
  a=b[b.hydro==1];c=b[controls.loc[b.index]]
  if label=='no12':a=a[~a.index.isin(top.index)]
  if label=='noTopGenome' and mag==top.iloc[0].mag:continue
  if label=='short':a=a[a.length<100]
  if label=='nohit':
   if not hits:continue
   a=a[~a.index.isin(hits)]
  if len(c)==0:continue
  def loc(d):return np.array([np.log(d.length)/.2,d.gc/.04]).T
  dist,idx=cKDTree(loc(c)).query(loc(a),k=1)
  for j in np.where(dist<=(.5 if label=='narrow' else 1.5))[0]:pairs.append([a.index[j],c.index[idx[j]]])
 if not pairs:continue
 p=np.array(pairs);X=Y[p];m=t.mag.values[p[:,0]]
 for time in [0,55]:
  z=pd.DataFrame(np.hstack([X[:,:,r.time.eq(time).values].sum(2),X[:,:,r.time.isin([3,6,12]).values].sum(2)])).groupby(m).sum()
  a,b,c,d=z.values.T;tot=np.maximum(a+b+c+d,1);u=a*d/tot;w=b*c/tot
  inds=rng.integers(0,len(u),(4000,len(u)))
  rows.append([label,len(p),time,sum(u>w),sum(w>u),u.sum()/w.sum(),*np.quantile(u[inds].sum(1)/w[inds].sum(1),[.025,.975])])
res=pd.DataFrame(rows,columns='label n time up down OR low high'.split())
print(res.round(2).to_string(index=False))
res.to_csv('results/stress.tsv',sep='\t',index=False)
