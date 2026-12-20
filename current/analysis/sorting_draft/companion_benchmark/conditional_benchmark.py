"""Frozen conditional + convergence filter on exact original simulated calls."""
from common import *
import sys
from Bio import Phylo
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import squareform
sys.path.insert(0,str(W/'upstream'));from robust_permutration import Tree
require_slurm();o=Path(sys.argv[1]);m=pd.read_csv(o/'main.tsv.gz',sep='\t',index_col=0);tr=pd.read_csv(o/'tree.tsv.gz',sep='\t',index_col=0).reindex(m.index);rp=pd.read_csv(o/'rp.tsv.gz',sep='\t',index_col=0).reindex(m.index);truth=pd.read_csv(o/'truth.tsv',sep='\t');p=pd.read_csv(o/'in/q4_species_pref.tsv',sep='\t').set_index('mag');t=read('genome_traits.tsv').set_index('mag');mags=p.index.tolist();mi={v:i for i,v in enumerate(mags)};trees=[Phylo.read(I/n,'newick') for n in ['bac120.tree','ar53.tree']];rows=[]
for key,col in [('RS','RS_all'),('RD','RD_all'),('DS','DS_all'),('km','km_all')]:
    calls=(m['q_'+key]<.05)&(tr['q_'+key]<.05)&(rp['q_'+key]<.05)&(np.sign(m['t_'+key])==np.sign(tr['t_'+key]))&(np.sign(m['t_'+key])==np.sign(rp['t_'+key]));names=m.index[calls].tolist();true=set(truth.loc[truth.variable.eq(key),'family'])
    if len(names)<2:
        rows.append(dict(variable=key,baseline_calls=len(names),baseline_true=len(set(names)&true),retained_calls=0,retained_true=0,status='too few baseline discoveries'));continue
    X,fn,_=membership(set(names),mags);x=X.toarray();inter=x.T@x;jac=inter/np.maximum(x.sum(0)[:,None]+x.sum(0)[None,:]-inter,1);groups=fcluster(linkage(squareform(np.clip(1-jac,0,1),checks=False),method='complete'),t=.2,criterion='distance');# Union exact physical proximity blocks with high-Jaccard carriage blocks.
    edges=W/'results/convergence/physical_operon_edges.tsv.gz';physical_edges=0
    if edges.exists():
        parent={int(g):int(g) for g in np.unique(groups)}
        def root(g):
            while parent[g]!=g:parent[g]=parent[parent[g]];g=parent[g]
            return g
        positions={f:i for i,f in enumerate(fn)}
        for line in gzip.open(edges,'rt'):
            a,b,*_=line.rstrip().split('\t')
            if a in positions and b in positions:
                xg,yg=root(int(groups[positions[a]])),root(int(groups[positions[b]]));parent[xg]=yg;physical_edges+=1
        groups=np.array([root(int(g)) for g in groups])
    ug=np.unique(groups)
    cov=np.column_stack([t.reindex(mags).completeness,t.reindex(mags).contamination,np.log10(t.reindex(mags).size_bp/(t.reindex(mags).completeness/100))]);ok=np.isfinite(p[col])&np.isfinite(cov).all(1);sels=set(np.array(mags)[ok]);cs=[];ys=[];zs=[];trans=np.zeros(len(fn),int)
    def fitch(cl):
        if cl.is_terminal():return (np.where(x[mi[cl.name]]>0,2,1).astype(np.uint8),np.zeros(len(fn),int)) if cl.name in mi else None
        ch=[v for c in cl.clades if (v:=fitch(c)) is not None]
        if not ch:return None
        ss,nn=ch[0]
        for s2,n2 in ch[1:]:ii=ss&s2;change=ii==0;nn=nn+n2+change;ss=np.where(change,ss|s2,ii)
        return ss,nn
    for tree in trees:
        trans+=fitch(tree.root)[1]
        tt=Tree(tree,sels);idx=[mi[a] for a in tt.tipnames];cs.append(tt.pic(x[idx])[0]);ys.append(tt.pic(p[col].to_numpy()[idx,None])[0][:,0]);zs.append(tt.pic(cov[idx])[0])
    xc=np.vstack(cs);y=np.concatenate(ys);z=np.vstack(zs);Q=np.linalg.qr(z)[0];xc-=Q@(Q.T@xc);y-=Q@(Q.T@y)
    gx=np.column_stack([xc[:,groups==g].mean(1) for g in ug]);scale=np.std(gx,axis=0);valid=scale>1e-8;gx=gx[:,valid]/scale[valid];vg=ug[valid];gram=gx.T@gx;alpha=.1*len(y);inv=np.linalg.inv(gram+alpha*np.eye(len(vg)));beta=inv@(gx.T@y);res=y-gx@beta;se=np.sqrt(np.maximum(np.mean(res**2)*np.diag(inv@gram@inv),1e-15));zscore=beta/se
    retained=[]
    for k,g in enumerate(vg):
        idx=np.where(groups==g)[0]
        if abs(zscore[k])>=1.96 and trans[idx].min()>=2:retained.extend(fn[i] for i in idx)
    btrue=len(set(names)&true);rtrue=len(set(retained)&true);bp=btrue/len(names);pr=rtrue/len(retained) if retained else np.nan
    rows.append(dict(variable=key,baseline_calls=len(names),baseline_true=btrue,baseline_precision=bp,retained_calls=len(retained),retained_true=rtrue,retained_precision=pr,precision_gain=pr-bp,retained_recall=rtrue/max(1,len(true)),inseparable_blocks=int(sum(np.sum(groups==g)>1 for g in ug)),physical_graph_available=edges.exists(),physical_edges=physical_edges,status='exploratory fixed conditional filter'))
pd.DataFrame(rows).to_csv(o/'conditional.tsv',sep='\t',index=False);print(pd.DataFrame(rows).to_string(index=False))
