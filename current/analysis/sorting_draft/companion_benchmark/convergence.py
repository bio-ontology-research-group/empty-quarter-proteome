"""Fitch lower-bound transitions and conditional phylogenetic association.
Ambiguous ancestral directions are not reported as resolved gains or HGT.
"""
from common import *
import sys,time
from Bio import Phylo
sys.path.insert(0,str(W/'upstream'))
from robust_permutration import Tree
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
require_slurm();start=time.monotonic();o=W/'results/convergence';o.mkdir(parents=True,exist_ok=True)
p=read('q4_species_pref.tsv').set_index('mag');t=read('genome_traits.tsv').set_index('mag');excluded=set((I/'excluded_genomes.txt').read_text().split());mags=[m for m in p.index if m not in excluded];p=p.loc[mags];t=t.reindex(mags)
cand=read('habitat_marker_candidates.tsv.gz',True);cand=cand[cand.rp_q<.05];markers=set(cand.family);counts={};rng=np.random.default_rng(20261205)
for line in gzip.open(I/'og_by_species.tsv.gz','rt'):
    f,d,car=line.rstrip('\n').split('\t');counts[f]=len(car.split(','))
controls=[];bins={}
for f,n in counts.items():
    if f not in markers and n>=20:bins.setdefault(int(np.log2(n)*2),[]).append(f)
for vals in bins.values():rng.shuffle(vals)
for _ in range(5000):
    target=counts[rng.choice(sorted(markers))];key=int(np.log2(target)*2)
    opts=sorted([k for k in bins if bins[k]],key=lambda k:abs(k-key))
    if opts:controls.append(bins[opts[0]].pop())
X,fn,_=membership(markers|set(controls),mags);X=X.toarray();fi={f:j for j,f in enumerate(fn)};mi={m:j for j,m in enumerate(mags)}
trees=[Phylo.read(I/n,'newick') for n in ['bac120.tree','ar53.tree']];sys.setrecursionlimit(100000)
def fitch(cl):
    if cl.is_terminal():return (np.where(X[mi[cl.name]]>0,2,1).astype(np.uint8),np.zeros(len(fn),int)) if cl.name in mi else None
    ch=[v for c in cl.clades if (v:=fitch(c)) is not None]
    if not ch:return None
    state,n=ch[0]
    for ss,nn in ch[1:]:
        inter=state&ss;change=inter==0;n=n+nn+change;state=np.where(change,state|ss,inter)
    return state,n
trans=sum(fitch(tr.root)[1] for tr in trees)
pd.DataFrame({'family':fn,'marker':[f in markers for f in fn],'carriers':X.sum(0),'minimum_transitions':trans,'transitions_per_carrier':trans/np.maximum(X.sum(0),1)}).to_csv(o/'fitch.tsv',sep='\t',index=False)
rows=[];colmap={'RS':'RS_all','RD':'RD_all','DS':'DS_all','km':'km_all'}
for key,col in colmap.items():
    names=list(dict.fromkeys(cand.loc[cand.variable.eq(key),'family']));j=[fi[f] for f in names];xx=X[:,j];inter=xx.T@xx;den=xx.sum(0)[:,None]+xx.sum(0)[None,:]-inter;jac=inter/np.maximum(den,1)
    if len(j)>1:groups=fcluster(linkage(squareform(np.clip(1-jac,0,1),checks=False),method='complete'),t=.2,criterion='distance')
    else:groups=np.ones(len(j),int)
    cov=np.column_stack([t.completeness,t.contamination,np.log10(t.size_bp/(t.completeness/100)),np.log(t.doubling_time_h)])
    ok=np.isfinite(p[col])&np.isfinite(cov).all(1);sels=set(np.array(mags)[ok]);cs=[];ys=[];zs=[]
    for tr in trees:
        if len(set(q.name for q in tr.get_terminals())&sels)<5:continue
        tree=Tree(tr,sels);idx=[mi[m] for m in tree.tipnames];cs.append(tree.pic(xx[idx])[0]);ys.append(tree.pic(p[col].to_numpy()[idx,None])[0][:,0]);zs.append(tree.pic(cov[idx])[0])
    xc=np.vstack(cs);y=np.concatenate(ys);z=np.vstack(zs);Q=np.linalg.qr(z)[0];xc-=Q@(Q.T@xc);y-=Q@(Q.T@y)
    # Collapse high-Jaccard loci before conditional fitting; never choose arbitrary
    # winners from an inseparable block. Ridge is a stability diagnostic, not causality.
    ug=np.unique(groups);gx=np.column_stack([xc[:,groups==g].mean(1) for g in ug]);scale=np.std(gx,axis=0);valid=scale>1e-8;gx=gx[:,valid]/scale[valid];vg=ug[valid]
    gram=gx.T@gx;alpha=.1*len(y);beta=np.linalg.solve(gram+alpha*np.eye(len(vg)),gx.T@y)
    for k,g in enumerate(vg):
        fam=[names[z] for z in np.where(groups==g)[0]];res=y-gx@beta;se=np.sqrt(np.mean(res**2)*np.linalg.inv(gram+alpha*np.eye(len(vg)))[k,k]);rows.append(dict(variable=key,module=int(g),families=';'.join(fam),n_families=len(fam),conditional_ridge_beta=beta[k],approx_ci_low=beta[k]-1.96*se,approx_ci_high=beta[k]+1.96*se,minimum_transitions=float(np.mean([trans[fi[f]] for f in fam])),status='inseparable carriage module' if len(fam)>1 else 'single-family diagnostic'))
pd.DataFrame(rows).to_csv(o/'conditional_diagnostics.tsv',sep='\t',index=False)
write_json(o/'summary.json',dict(markers=len(markers),controls=len(controls),seconds=time.monotonic()-start,modules=len(rows),inseparable=sum(r['n_families']>1 for r in rows),biological_prioritisation='WAIT for exact planted benchmark; no causal claims',interval='ridge approximation, not selection-adjusted'))
(o/'README.md').write_text('Question: can convergence and conditional models separate genomic companions?\nData: frozen markers and 5,000 prevalence-matched nonmarkers.\nMethod: Fitch minimum transitions; quality/growth-adjusted independent contrasts; high-Jaccard blocks and ridge diagnostic.\nResult: see summary and conditional_diagnostics; approximate intervals are diagnostic only. Biological ranking is withheld until planted-signal precision improves by ≥20 percentage points. Parsimony does not identify HGT or resolve gain/loss direction. Physical-operon grouping and benchmark remain required.\n')
print((o/'summary.json').read_text())
