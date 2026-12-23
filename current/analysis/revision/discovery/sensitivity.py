"""Sensitivity of the full-library Negev estimates to genomes and libraries."""
import pandas as pd,numpy as np,itertools,re
t=pd.read_table('data/genes.tsv');t['mag']=t.ct.str.split(':').str[0]
lib=pd.read_table('results/library.tsv');Y=pd.read_table('data/rna_counts.tsv')[lib.run_accession].values
p=np.loadtxt('results/matches.tsv',dtype=int);X=Y[p];m=t.mag.values[p[:,0]]
def est(keep_lib,phase,sets=slice(None)):
 def counts(w):
  V=X[sets][:,:,(w&keep_lib)].sum(2);return np.stack([V[:,0],V[:,1:].mean(1)],1)
 z=pd.DataFrame(np.hstack([counts(lib.time.isin(phase).values),counts(lib.time.isin([3,6,12]).values)])).groupby(m[sets]).sum()
 a,b,c,d=z.values.T;tot=np.maximum(a+b+c+d,1);return (a*d/tot).sum()/(b*c/tot).sum()
al=np.ones(len(lib),bool);o={}
cand=pd.Series(X[:,0,:].sum(1)).groupby(m).sum().sort_values(ascending=False)
o['candidate_reads']=int(cand.sum());o['top_genome']=cand.index[0];o['top_genome_reads']=int(cand.iloc[0])
g=pd.Series(Y[p[:,0]].sum(1),index=p[:,0]).sort_values(ascending=False);o['top12_share']=float(g.iloc[:12].sum()/g.sum())
for k,ph in [('dry',[0]),('late',[55])]:
 o[k]=est(al,ph);o[k+'_no_top']=est(al,ph,m!=cand.index[0]);o[k+'_no_top3']=est(al,ph,~np.isin(m,cand.index[:3]))
 v=[]
 for drop in itertools.product(*[lib.index[lib.time.eq(x)] for x in ph+[3,6,12]]):
  kl=al.copy();kl[list(drop)]=False;v.append(est(kl,ph))
 o[k+'_omit_n']=len(v);o[k+'_omit_min']=min(v);o[k+'_omit_max']=max(v)
pd.Series(o).to_csv('results/sensitivity_replayed.tsv',sep='\t',header=False);print(pd.Series(o).to_string())
