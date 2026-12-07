"""Condition-tested fitness availability gate and species-blocked ablation.
Frozen labels: ionic/osmotic, iron limitation, carbon utilisation, motility.
Untested conditions never become negative phenotypes.
"""
from common import *
import sqlite3,re,time
from scipy.optimize import minimize
from scipy.special import expit
require_slurm();start=time.monotonic();o=W/'results/fitness';o.mkdir(parents=True,exist_ok=True)
database=W/'downloads/feba.db'
if not database.exists():
    import tempfile,atexit,shutil
    unpack=Path(tempfile.mkdtemp(prefix='fitness-',dir=str(W/'tmp')))
    atexit.register(shutil.rmtree,unpack,True)
    database=unpack/'feba.db'
    with gzip.open(W/'downloads/feba.db.gz','rb') as src,database.open('wb') as dst:
        shutil.copyfileobj(src,dst,8<<20)
con=sqlite3.connect('file:'+str(database)+'?mode=ro',uri=True)
schema={r[0]:con.execute('PRAGMA table_info('+r[0]+')').fetchall() for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
write_json(o/'schema.json',schema)
e=pd.read_sql_query('SELECT * FROM Experiment',con);e.to_csv(o/'experiments.tsv.gz',sep='\t',index=False)
patterns={'ionic_osmotic':r'\bnacl\b|\bkcl\b|osmotic|salinity|salt stress|sodium chloride|potassium chloride','iron_limitation':r'iron limitation|iron limiting|iron depletion|iron starvation|dipyridyl|bipyridyl|deferoxamine','carbon_utilisation':r'carbon source','motility':r'motility|swarming|swimming'}
e['label_text']=e.astype(str).agg(' '.join,axis=1).str.lower();ed=[]
for cl,pat in patterns.items():
    z=e[e.label_text.str.contains(pat,regex=True)];ed.extend([dict(orgId=r.orgId,expName=r.expName,condition_class=cl) for r in z.itertuples()])
ed=pd.DataFrame(ed);ed.to_csv(o/'frozen_condition_classes.tsv',sep='\t',index=False)
b=read('shortlist/fitness_best_hits.tsv.gz',True).drop_duplicates('q');b=b[b.orgId.notna()];genes=b[['orgId','locusId']].drop_duplicates();con.execute('CREATE TEMP TABLE selected_genes(orgId TEXT,locusId TEXT,PRIMARY KEY(orgId,locusId))');con.executemany('INSERT INTO selected_genes VALUES (?,?)',genes.itertuples(index=False,name=None));con.execute('CREATE TEMP TABLE selected_experiments(orgId TEXT,expName TEXT,PRIMARY KEY(orgId,expName))');con.executemany('INSERT INTO selected_experiments VALUES (?,?)',ed[['orgId','expName']].drop_duplicates().itertuples(index=False,name=None))
f=pd.read_sql_query('SELECT f.orgId,f.locusId,f.expName,f.fit,f.t FROM GeneFitness f JOIN selected_genes g ON f.orgId=g.orgId AND f.locusId=g.locusId JOIN selected_experiments e ON f.orgId=e.orgId AND f.expName=e.expName',con).merge(ed,on=['orgId','expName']);f['defect']=(f.fit<-1)&(f.t<-4)
f.to_csv(o/'tested_fitness.tsv.gz',sep='\t',index=False)
g=f.groupby(['orgId','locusId','condition_class']).agg(tested=('expName','nunique'),defect=('defect','max'),minimum_fitness=('fit','min')).reset_index();d=b.merge(g,on=['orgId','locusId']);d['homology_group']=d.orgId+':'+d.locusId
# Habitat effects taken from frozen screen, never fitness-trained; missing stays missing.
c=read('habitat_tests_by_family.tsv.gz',True).set_index('family');pv=c[['t_RS','t_RD','t_DS','t_km','pfam']].rename(columns={k:'t_'+k for k in []});pv=pv.rename(columns={'t_'+k:k for k in ['RS','RD','DS','km']});d=d.merge(pv,left_on='q',right_index=True,how='left');lit=read('shortlist/shortlist_unassigned_literature.tsv',True);d['literature_informed']=d.q.isin(lit.family)
# Connected target/operon groups: shortlist same-locus family adjacency, independent
# of habitat/fitness labels. Exclude overlapping groups from species-heldout training.
parent={q:q for q in d.q.unique()}
def root(x):
    while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
    return x
def union(a,b):
    if a in parent and b in parent:parent[root(a)]=root(b)
for _,z in d.groupby('homology_group'):
    qs=z.q.unique()
    for q in qs[1:]:union(qs[0],q)
l=read('shortlist/shortlist_loci_genes.tsv.gz',True)
for r in l[l.offset.abs()<=5].itertuples():union(r.focal_family,r.family)
d['blocked_group']=d.q.map(root);d.to_csv(o/'analysis_rows.tsv.gz',sep='\t',index=False)
def predict(x,y,xt):
    center=x.mean(0);scale=np.maximum(x.std(0),1e-6);x=(x-center)/scale;xt=(xt-center)/scale;x=np.c_[np.ones(len(x)),x];xt=np.c_[np.ones(len(xt)),xt]
    def loss(b):
        eta=x@b;val=np.sum(np.logaddexp(0,eta)-y*eta)+.5*np.sum(b[1:]**2);grad=x.T@(expit(eta)-y)+np.r_[0,b[1:]];return val,grad
    fit=minimize(loss,np.zeros(x.shape[1]),jac=True,method='L-BFGS-B');return expit(xt@fit.x)
records=[];gates=[]
for label,z0 in d.groupby('condition_class'):
    # Mapping several desert families to one mutant is one independent target.
    z0=z0.sort_values('bits',ascending=False).drop_duplicates(['homology_group']);ng=z0.blocked_group.nunique();ns=z0.orgId.nunique();passed=ng>=30 and ns>=3 and z0.defect.nunique()==2
    gates.append(dict(condition_class=label,independent_groups=ng,experimental_species=ns,tested_genes=len(z0),positive=int(z0.defect.sum()),gate_pass=passed))
    if not passed:continue
    for sensitivity,z in [('all',z0),('exclude_literature',z0[~z0.literature_informed])]:
        base=pd.concat([z[['pid','qlen','f','share']].apply(pd.to_numeric,errors='coerce').fillna(0),pd.get_dummies(z.pcat.fillna('missing'),prefix='neighbour',dtype=float)],axis=1).to_numpy(float)
        # Fixed outcome-independent domain hash augments the baseline.
        import hashlib
        domain=np.zeros((len(z),64))
        for ii,txt in enumerate(z.pfam.fillna('')):
            for token in str(txt).split(','):
                if token and token!='-':domain[ii,int(hashlib.sha256(token.encode()).hexdigest()[:8],16)%64]=1
        base=np.column_stack([base,domain])
        hab=z.reindex(columns=['RS','RD','DS','km']).apply(pd.to_numeric,errors='coerce');full=np.column_stack([base,hab.fillna(0).to_numpy(),hab.notna().astype(float).to_numpy()]);yy=z.defect.astype(float).to_numpy()
        for org in sorted(z.orgId.unique()):
            test=(z.orgId==org).to_numpy();bg=set(z.loc[test,'blocked_group']);train=(~test)&(~z.blocked_group.isin(bg).to_numpy())
            if train.sum()<30 or len(np.unique(yy[train]))<2:continue
            p0=predict(base[train],yy[train],base[test]);p1=predict(full[train],yy[train],full[test]);actual=yy[test];k=max(1,int(np.ceil(.2*len(actual))));pr0=actual[np.argsort(-p0)[:k]].mean();pr1=actual[np.argsort(-p1)[:k]].mean()
            records.append(dict(condition_class=label,sensitivity=sensitivity,heldout_species=org,n_test=len(actual),n_train=int(train.sum()),brier_baseline=float(np.mean((actual-p0)**2)),brier_habitat=float(np.mean((actual-p1)**2)),brier_improvement=float(np.mean((actual-p0)**2-(actual-p1)**2)),precision20_baseline=pr0,precision20_habitat=pr1,precision20_improvement=pr1-pr0,prevalence_baseline=float(np.mean((actual-yy[train].mean())**2))))
gates=pd.DataFrame(gates);gates.to_csv(o/'gate.tsv',sep='\t',index=False);r=pd.DataFrame(records);r.to_csv(o/'heldout.tsv',sep='\t',index=False);summary=[]
if len(r):
    for (cl,sens),z in r.groupby(['condition_class','sensitivity']):
        lo,hi=ci(z.brier_improvement);lp,hp=ci(z.precision20_improvement);summary.append(dict(condition_class=cl,sensitivity=sens,species=len(z),brier_improvement=z.brier_improvement.mean(),ci_low=lo,ci_high=hi,precision20_improvement=z.precision20_improvement.mean(),precision_ci_low=lp,precision_ci_high=hp,interpretation='supports added habitat information' if lo is not None and lo>1e-5 else ('refutes predictive gain' if hi is not None and hi< -1e-5 else 'inconclusive')))
pd.DataFrame(summary).to_csv(o/'summary.tsv',sep='\t',index=False)
(o/'README.md').write_text('Question: does habitat add condition-specific fitness prediction beyond sequence/neighbours?\nData: bounded homologues and explicitly tested Fitness Browser conditions.\nMethod: fixed condition dictionary; defect fit<−1 and t<−4; species holdout excludes homologous and known operon groups; ridge logistic ablation; species-bootstrap 95% intervals, precision at 20% matched coverage.\nResults: gate.tsv and summary.tsv report all available classes including failures. EC-specific predictions await conductivity. Only known operon links can be blocked; broader homology leakage remains a limitation. An absence of a tested condition is never a negative phenotype.\n')
write_json(o/'timing.json',{'seconds':time.monotonic()-start,'tested_rows':len(f),'gates':gates.to_dict('records')});print((o/'timing.json').read_text())
