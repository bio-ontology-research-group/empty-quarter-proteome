"""Synthetic data of 24 Nov 2026 (360 species on random trees, 200 families). Writes OUT_DIR (default mini).
mini2/ differs in RS only: a Brownian-motion phenotype to which og0-og9 add 0.5 (that step was not kept); mini2/ is shipped as used.
Usage: python3 mkmini.py [OUT_DIR]   (seed 3)"""
import sys, os
OUT = sys.argv[1] if len(sys.argv) > 1 else "mini"; os.makedirs(OUT, exist_ok=True)
import numpy as np, pandas as pd, gzip
from Bio import Phylo
from Bio.Phylo.BaseTree import Tree, Clade
rng=np.random.default_rng(3)
def rtree(names):
    cl=[Clade(branch_length=rng.exponential(.1),name=n) for n in names]
    while len(cl)>1:
        i,j=rng.choice(len(cl),2,replace=False); a,b=cl[i],cl[j]
        cl=[c for k,c in enumerate(cl) if k not in (i,j)]+[Clade(branch_length=rng.exponential(.05),clades=[a,b])]
    return Tree(root=cl[0])
nb=['b%d'%i for i in range(300)]; na=['a%d'%i for i in range(60)]
tb=rtree(nb); ta=rtree(na)
Phylo.write(tb,OUT+'/bac120.tree','newick'); Phylo.write(ta,OUT+'/ar53.tree','newick')
mags=nb+na; n=len(mags)
P=pd.DataFrame({'mag':mags})
for k in ['RS','RD','DS']: P[k+'_all']=rng.normal(size=n); P[k+'_all_n']=12
P['km_all']=rng.normal(500,100,n); P['km_all_nsite']=15
P.to_csv(OUT+'/q4_species_pref.tsv',sep='\t',index=False)
pd.DataFrame({'mag':mags,'completeness':90.,'contamination':1.,'size_bp':3e6}).to_csv(OUT+'/genome_traits.tsv',sep='\t',index=False)
with gzip.open(OUT+'/og_by_species.tsv.gz','wt') as f:
    for j in range(200):
        s=[m for m in mags if rng.random()<rng.uniform(.1,.6)]
        f.write('og%d\t0\t%s\n'%(j,','.join(s)))
pd.DataFrame({'mag':mags,**{'se_'+k:rng.uniform(.1,.5,n) for k in ['RS','RD','DS']},'se_km':rng.uniform(5,20,n)}).to_csv(OUT+'/se.tsv',sep='\t',index=False)
