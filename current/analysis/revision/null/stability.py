"""Resample sites for simulated genes with catalogue-wide adjustment."""
import sys,os,gzip,time,types
import pandas as pd,numpy as np,scipy.sparse as sp
from pathlib import Path
from Bio import Phylo
from scipy.special import stdtr
from scipy.stats import false_discovery_control
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).parent
study=root.parents[1]/'sorting_draft'
raw=Path(sys.argv[1]) if len(sys.argv)>1 else root/'results'
out=root/'stability';out.mkdir(exist_ok=True)
sys.setrecursionlimit(100000)
def read(p):return pd.read_table(p,index_col=0)
d=study/'inputs' if __name__=='stability' else raw/'s01/in'
a=types.SimpleNamespace(d=d,stratum='family',cov_both=True)
s=(root/'source/habitat_markers.py').read_text()
exec(s[s.index('T = pd.read_csv'):s.index('rows, cols, ogs')])
exec(s[s.index('def test('):s.index('res = pd.DataFrame')])
s=(root/'source/tree_markers.py').read_text()
exec(s[s.index('def load('):s.index('def bh(')])
trees=[load(d/f) for f in ('bac120.tree','ar53.tree')]
z=(study/'site_resample.py').read_text()
pref=compile(z[z.index('z = np.load'):z.index("os.makedirs(f'{W}/in")],'preferences','exec')
def make(draw):
 env=dict(np=np,pd=pd,sp=sp,os=os,IN=str(study/'inputs'),DRAW=draw)
 exec(pref,env)
 return env['out'].set_index('mag').reindex(T.index)
def loadsim(i):
 w=raw/f's{i:02}'
 if (out/f's{i:02}.npz').exists():return
 rows=[];ptr=[0];names=[]
 with gzip.open(w/'in/og_by_species.tsv.gz','rt') as f:
  for line in f:
   name,_,lst=line.strip().split('\t'); names.append(name)
   rows.extend(mi[x] for x in lst.split(','));ptr.append(len(rows))
 X=sp.csc_matrix((np.ones(len(rows),np.float32),rows,ptr),shape=(len(T),len(names)))
 h=read(w/'main.tsv.gz');b=read(w/'tree.tsv.gz')
 assert list(h.index)==names==list(b.index)
 calls=[]
 for key in ['RS','RD','DS','km']:
  u=read(w/f'permutation_{key}.tsv.gz').reindex(h.index)
  mask=(h['q_'+key]<.05)&(b['q_'+key]<.05)&(u.q<.05)&(u.t*h['t_'+key]>0)&(u.t*b['t_'+key]>0)
  assert mask.sum()==pd.read_table(w/f'counts_{key}.tsv').three_test.iat[0]
  for j in np.flatnonzero(mask):calls.append([key,j,names[j],np.sign(u.t.iat[j])])
 pd.DataFrame(calls,columns=['key','j','family','sign']).to_csv(out/f's{i:02}.tsv',sep='\t',index=False)
 sp.save_npz(out/f's{i:02}.npz',X,compressed=False)
def models(p,key,grid=(1.,.95,.9,.8,.7,.5,.3)):
 col=key+'_all';ncol=col+('_nsite' if key=='km' else '_n')
 sel=p.index[(p[ncol]>=10)&p[col].notna()&T.completeness.notna()]
 idx=T.index.get_indexer(sel);g=pd.factorize(T.loc[sel,'stratum'])[0]
 y=p.loc[sel,col].to_numpy(float);C=T.loc[sel,['completeness','contamination','size']].values
 best=None
 for lam in grid:
  M,V,tips=zip(*(contrasts(transform(tr,lam),set(sel),lam) for tr in trees))
  ids=[T.index.get_indexer(t) for t in tips]
  Z=sp.block_diag([sp.csr_matrix(m) for m in M],format='csr')
  it=np.concatenate(ids)
  yc=Z@p.iloc[it][col].to_numpy(np.float32)
  Cc=Z@T.iloc[it][['completeness','contamination','size']].to_numpy(np.float32)
  yr=yc-Cc@np.linalg.lstsq(Cc,yc,rcond=None)[0];k=len(yr)
  ll=-.5*k*np.log(yr@yr/k)-.5*np.log(np.concatenate(V)).sum()
  if best is None or ll>best[0]:best=(ll,lam,Z,it,yr,np.linalg.qr(Cc)[0])
 return idx,g,y,C,best
def fit(X,model):
 idx,g,y,C,(_,lam,Z,it,yr,Q)=model
 t,df,gs,ng=test(y,g,C,X[idx])
 row,col=gs.nonzero()
 varies=np.bincount(col[gs.data<ng[row]],minlength=len(t))
 j=np.flatnonzero(varies>=3)
 q=false_discovery_control(2*stdtr(df,-abs(t[j])))
 a=X[it][:,j]
 n=np.asarray(a.sum(0)).ravel()
 B=(Z@a).astype(float)
 proj=B.T@Q
 ss=np.asarray(B.power(2).sum(0)).ravel()-(proj**2).sum(1)
 xy=B.T@yr-proj@(Q.T@yr)
 r=np.clip(xy/np.sqrt(np.maximum(ss,1e-12)*(yr@yr)),-.999999,.999999)
 ok=(n>=5)&(len(it)-n>=5)&(ss>=1e-8)
 df=len(yr)-4
 tt=r*np.sqrt(df/(1-r*r))
 qt=np.ones(len(j));qt[ok]=false_discovery_control(2*stdtr(df,-abs(tt[ok])))
 both=j[(q<.05)&(qt<.05)&(t[j]*tt>0)]
 return both,t,lam
def drawone(draw):
 start=time.time()
 p=P.reindex(T.index) if draw==0 else make(draw)
 records=[]
 for key in ('RS','RD','DS','km'):
  model=models(p,key)
  for i,(X,targets) in enumerate(sets,1):
   if not (targets.key==key).any():continue
   j,t,lam=fit(X,model)
   for r in targets[targets.key==key].itertuples():
    records.append([draw,i,key,r.family,lam,r.j in j and np.sign(t[r.j])==r.sign])
   if draw==0:
    ref=pd.read_table(raw/f's{i:02}'/f'counts_{key}.tsv').two_test.iat[0]
    print(key,i,len(j),ref,lam,round(time.time()-start,1),flush=True)
 a=pd.DataFrame(records,columns=['draw','simulation','key','family','lambda','returned'])
 a.to_csv(out/f'd{draw:03}.tsv',sep='\t',index=False)
 print(draw,len(a),a.returned.sum(),round(time.time()-start,2),flush=True)
if __name__=='__main__':
 import multiprocessing as mp
 count=10
 with ProcessPoolExecutor(4,mp_context=mp.get_context('fork')) as pool:list(pool.map(loadsim,range(1,count+1)))
 sets=[(sp.load_npz(out/f's{i:02}.npz'),pd.read_table(out/f's{i:02}.tsv')) for i in range(1,count+1)]
 with ProcessPoolExecutor(int(os.getenv('JOBS','5')),mp_context=mp.get_context('fork')) as pool:
  list(pool.map(drawone,[j for j in range(101) if not (out/f'd{j:03}.tsv').exists()]))
