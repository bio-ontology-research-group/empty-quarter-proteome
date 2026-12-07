from common import *
from Bio import SeqIO
import sys
require_slurm();mode=sys.argv[1];S=W.parent/'shared';o=W/'results/external_secondary';o.mkdir(exist_ok=True)
if mode=='targets':
    fit=pd.read_csv(W/'results/convergence/fitch.tsv',sep='\t').set_index('family');markers=set(fit.index[fit.marker]);pool=set(fit.index);seq={}
    for r in SeqIO.parse('/project/k10018/empty-quarter/data/catalog/proteins/orthogroups/all_rep_proteins.faa','fasta'):
        if r.id in pool:seq[r.id]=str(r.seq).rstrip('*')
    available=sorted(set(seq)-markers);controls=[];rng=np.random.default_rng(20261205)
    for f in rng.choice(sorted(markers),1000,replace=True):
        if f not in seq:continue
        distance=np.array([abs(np.log((len(seq[c])+1)/(len(seq[f])+1)))+abs(np.log((fit.loc[c,'carriers']+1)/(fit.loc[f,'carriers']+1))) for c in available]);k=int(np.argmin(distance));controls.append(available.pop(k))
    with open(o/'targets.faa','w') as out:
        for f in sorted(markers|set(controls)):
            if f in seq:out.write('>'+f+'\n'+seq[f]+'\n')
    pd.DataFrame({'family':sorted(markers|set(controls)),'marker':[f in markers for f in sorted(markers|set(controls))]}).to_csv(o/'frozen_families.tsv',sep='\t',index=False)
g=pd.read_csv(S/'data_genomes.tsv',sep='\t');g=g[(g.collection.eq('qaidam')|g.published_cohort.astype(str).str.lower().eq('true'))]
if mode=='pilot':g=g.iloc[:16]
with open(o/('query_'+mode+'.faa'),'w') as out:
    for r in g.itertuples():
        with open(r.proteins) as src:
            for line in src:
                if line.startswith('>'):out.write('>'+r.genome+'|'+line[1:].split()[0]+'\n')
                else:out.write(line.replace('*',''))
