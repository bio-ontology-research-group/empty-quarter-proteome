"""Shared readers. All execution belongs inside a Slurm allocation."""
from pathlib import Path
import os, gzip, json, numpy as np, pandas as pd
from scipy import sparse
W=Path(os.environ.get('WORK_ROOT','/scratch/project/k10018/work/extensions-20261205/proteome'))
I=W/'inputs'; E=W/'existing'
def require_slurm():
    if not os.environ.get('SLURM_JOB_ID'): raise RuntimeError('Analysis requires Slurm')
def read(name, existing=False): return pd.read_csv((E if existing else I)/name,sep='\t')
def membership(families=None,mags=None,min_n=0):
    if mags is None: mags=read('genome_traits.tsv').mag.tolist()
    mi={m:i for i,m in enumerate(mags)}; rows=[];cols=[];names=[]
    for line in gzip.open(I/'og_by_species.tsv.gz','rt'):
        f,d,car=line.rstrip('\n').split('\t')
        if families is not None and f not in families: continue
        ids=[mi[x] for x in car.split(',') if x in mi]
        if len(ids)<min_n: continue
        rows.extend(ids);cols.extend([len(names)]*len(ids));names.append(f)
    return sparse.csc_matrix((np.ones(len(rows),np.float32),(rows,cols)),shape=(len(mags),len(names))),names,mags

def ci(x,rng=None,n=2000):
    x=np.asarray(x);x=x[np.isfinite(x)];rng=rng or np.random.default_rng(20261205)
    if len(x)<2:return [None,None]
    return np.quantile([rng.choice(x,len(x)).mean() for _ in range(n)],[.025,.975]).tolist()
def write_json(path,d): Path(path).write_text(json.dumps(d,indent=2,default=str)+'\n')
def bh(p):
    p=np.asarray(p); o=np.argsort(p); q=np.ones(len(p));q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];return np.minimum(q,1)
