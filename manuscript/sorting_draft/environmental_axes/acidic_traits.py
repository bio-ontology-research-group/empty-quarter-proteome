from common import *
import sys
from Bio import Phylo
from scipy.stats import t as tdist
sys.path.insert(0,str(W/'upstream'));from robust_permutration import Tree
require_slurm();label=sys.argv[1] if len(sys.argv)>1 else 'environment';o=W/'results'/label;p=pd.read_csv(o/'species_preferences.tsv',sep='\t');t=read('genome_traits.tsv').set_index('mag');og=pd.read_csv(W/'metadata/predicted_ogt.tsv',sep='\t');og['mag']=og.genome_id.str.replace(r'^eq__','',regex=True);t['predicted_ogt_c']=og.drop_duplicates('mag').set_index('mag').predicted_ogt_c.reindex(t.index);trees=[Phylo.read(I/n,'newick') for n in ['bac120.tree','ar53.tree']];rows=[]
for axis,b in p.groupby('axis'):
    tt=t.join(b.set_index('mag').preference);tt['log_size']=np.log10(tt.size_bp/(tt.completeness/100));tt['log_dt']=np.log(tt.doubling_time_h)
    for outcome in ['acidic_excess','pi_median','frac_pi_lt5','predicted_ogt_c']:
        cov=['completeness','contamination','log_size','log_dt','preference'];valid=tt[[outcome]+cov].replace([np.inf,-np.inf],np.nan).dropna();cs=[];ys=[]
        for tree in trees:
            if len(set(q.name for q in tree.get_terminals())&set(valid.index))<10:continue
            tr=Tree(tree,set(valid.index));cs.append(tr.pic(valid.loc[tr.tipnames,cov].to_numpy())[0]);ys.append(tr.pic(valid.loc[tr.tipnames,[outcome]].to_numpy())[0][:,0])
        if not cs:continue
        x=np.vstack(cs);y=np.concatenate(ys);beta=np.linalg.lstsq(x,y,rcond=None)[0];res=y-x@beta;df=len(y)-x.shape[1];se=np.sqrt((res@res/df)*np.linalg.pinv(x.T@x)[-1,-1]);lo,hi=beta[-1]+np.array([-1,1])*tdist.ppf(.975,df)*se;pv=2*tdist.sf(abs(beta[-1]/se),df)
        rows.append(dict(axis=axis,outcome=outcome,n_genomes=len(valid),slope=beta[-1],ci_low=lo,ci_high=hi,p=pv,model='Brownian PIC; quality/size/growth adjusted'))
r=pd.DataFrame(rows)
if len(r):r['q']=bh(r.p)
r.to_csv(o/'acidic_and_OGT_traits.tsv',sep='\t',index=False);print(r.to_string(index=False))
