import engine as e
import multiprocessing as mp
import numpy as np,pandas as pd,os,time
from pathlib import Path
out=Path('ranking');out.mkdir(exist_ok=True)
def file(r,k,m):return e.out/f'{r}-train-{k}-{m}.tsv.gz'
def gate(job):
 r,k=job
 a=pd.read_table(file(r,k,'base'),index_col=0)
 a=a[a.hit!=0].copy()
 for mode in ('quality','exact'):
  f=pd.read_table(file(r,k,mode),index_col=0)
  a[mode]=f.hit.reindex(a.index)==a.hit
 w=e.partition(r,'train')
 ix=e.ids.get_indexer(a.index)
 assert min(ix,default=0)>=0
 for mode in ['refined','kit','known']+[f'trip{i}' for i in range(1,6)]:
  p=e.prefs(e.raw(w,k,mode),k)
  a[mode]=e.two(p,k)[ix]==a.hit
 a['eligible']=a[['quality','exact','refined','kit','known','trip1','trip2','trip3','trip4','trip5']].all(axis=1)
 a.to_csv(out/f'{r}-{k}.tsv',sep='\t')
 print(r,k,len(a),a.eligible.sum(),flush=True)
def boot(job):
 r,k,kind,seed=job
 sites=e.km.index[~e.km.index.isin(e.regions[r])].to_numpy()
 assert set(sites).isdisjoint(e.regions[r])
 if kind=='block':
  rng=np.random.default_rng(710000+seed)
  pos=e.km.index.get_indexer(sites)
  parts=np.split(sites,np.flatnonzero(np.diff(pos)>1)+1)
  blocks=[p[i:i+10] for p in parts for i in range(0,len(p),10)]
  draw=np.concatenate([blocks[i] for i in rng.integers(len(blocks),size=len(blocks))])
 else:
  draw=np.random.default_rng(1000+seed).choice(sorted(sites),len(sites),replace=True)
 data,idx,sign=work[r,k]
 record=[]
 for unique in ([False,True] if k=='km' or kind=='site' else [False]):
  p=e.prefs(data,k,draw,unique)
  calls=e.two(p,k)
  record.append([r,k,kind,seed,unique,int((p[k+'_all_n']>=10).sum()),int(np.count_nonzero(calls)),''.join(map(str,(calls[idx]==sign).astype(int)))])
 return record
def run():
 global work
 jobs=[(r,k) for r in e.regions for k in e.keys]
 poolsize=int(os.getenv('JOBS',9))
 ctx=mp.get_context('fork')
 with ctx.Pool(min(poolsize,6)) as pool:
  list(pool.imap_unordered(gate,jobs))
 work={};todo=[]
 for r,k in jobs:
  a=pd.read_table(out/f'{r}-{k}.tsv',index_col=0).query('eligible==True')
  if len(a):
   work[r,k]=e.raw(e.partition(r,'train'),k),e.ids.get_indexer(a.index),a.hit.values
   for kind in ['block','site']:
    todo.extend((r,k,kind,i) for i in range(1,101))
 with ctx.Pool(poolsize) as pool, open(out/'support.tsv','w') as f:
  print('region key kind seed distinct species both signs'.replace(' ','\t'),file=f)
  for i,result in enumerate(pool.imap_unordered(boot,todo)):
   for row in result:print(*row,sep='\t',file=f)
   if i%20==0:print('completed',i,len(todo),flush=True);f.flush()
if __name__=='__main__':
 e.inputs()
 run()
