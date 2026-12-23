"""Clean-build root versus subsurface markers in the Northwest China genomes.
Searches the representatives of markers that the earlier search did not include, with the same settings,
and assigns matched families from the families already searched (never a marker of either build)."""
import sys,gzip,subprocess
import numpy as np,pandas as pd
from pathlib import Path
from scipy.optimize import linear_sum_assignment
W=Path('/scratch/project/k10018/work/proteome-clean-20261223');O=W/'china';O.mkdir(exist_ok=True)
X=Path('/scratch/project/k10018/work/extensions-20261205')
old=pd.read_table(X/'proteome/results/external_secondary/frozen_families.tsv')
m=pd.read_table(W/'clean_RD_markers.tsv')
if sys.argv[1]=='prepare':
    need=set(m.family)-set(old.family);seq={};k=None
    for l in open('/project/k10018/empty-quarter/data/catalog/proteins/orthogroups/all_rep_proteins.faa'):
        if l[0]=='>':k=l[1:].split()[0];k=k if k in need else None
        elif k:seq[k]=seq.get(k,'')+l.strip().rstrip('*')
    assert set(seq)==need,(len(seq),len(need))
    (O/'targets.faa').write_text(''.join(f'>{k}\n{v}\n' for k,v in sorted(seq.items())))
    g=pd.read_table(X/'shared/data_genomes.tsv');g=g[g.genome.str.startswith('li2026__GCA_')]
    assert len(g)==1701
    with open(O/'query.faa','w') as out:
        for r in g.itertuples():
            for line in open(r.proteins):
                out.write('>'+r.genome+'|'+line[1:].split()[0]+'\n' if line[0]=='>' else line.replace('*',''))
    print('new targets',len(seq))
else:
    rows=set()
    for path,op in [(X/'proteome/results/external_secondary/hits.tsv.gz',gzip.open),(O/'hits.tsv',open)]:
        with op(path,'rt') as f:
            for l in f:
                if not l.startswith('li2026__GCA'):continue
                q,t,pid,qc,tc,_=l.split('\t')
                if float(pid)>=50 and float(qc)>=.8 and float(tc)>=.8:rows.add((q.split('|')[0],t))
    marker=set(m.family);oldmarker=set(old.family[old.marker])
    pool=sorted(set(old.family[~old.marker])-marker)
    members={}
    with gzip.open(W/'clean/analysis/sorting_draft/inputs/og_by_species.tsv.gz','rt') as f:
        keys=marker|set(pool)
        for line in f:
            k,_,c=line.rstrip('\n').split('\t')[:3]
            if k in keys:members[k]=len(c.split(','))
    size={}
    for fa in [X/'proteome/results/external_secondary/targets.faa',O/'targets.faa']:
        for l in open(fa):
            if l[0]=='>':k=l[1:].strip();size[k]=0
            else:size[k]+=len(l.strip())
    assert marker<=set(members)&set(size)
    pool=[k for k in pool if k in members and k in size]
    vec=lambda a:np.log1p([[members[k],size[k]] for k in a])
    i,j=linear_sum_assignment(abs(vec(m.family)[:,None,:]-vec(pool)[None,:,:]).sum(axis=2))
    m['direction']=np.sign(m.screen_t);m['control']=np.array(pool)[j];m['original_marker']=m.family.isin(oldmarker)
    m['species']=m.family.map(members);m['length']=m.family.map(size)
    m.to_csv(O/'clean_families.tsv',sep='\t',index=False)
    keep=marker|set(m.control)
    pd.DataFrame(sorted(r for r in rows if r[1] in keep)).to_csv(O/'clean_presence.tsv.gz',sep='\t',header=False,index=False)
    print(len(m),m.original_marker.sum(),m.direction.value_counts().to_dict(),len(rows))
