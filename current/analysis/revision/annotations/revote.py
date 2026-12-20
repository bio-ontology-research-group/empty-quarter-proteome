"""Recount all eligible neighbour votes with uncapped, uniquely modal release COGs."""
from reconcile import ROOT,PROJECT,OUT,RESULTS,RULES,read
import gzip,numpy as np,pandas as pd
from collections import defaultdict, Counter
from scipy.stats import fisher_exact
edges=read(ROOT/'sorting_draft/inputs/og_neighbours.tsv.gz').query('n_genera>=5 and n_genera_adjacent>=3').copy()
base=read(RESULTS/'neighbour_calls_by_family.tsv.gz',index_col='og')
a=read(OUT/'reconciled_families.tsv.gz',index_col='og',keep_default_na=False)
target=a.index[a.release_unassigned]
edges=edges[edges.og.isin(target)]
needed=set(edges.partner)
cnt=defaultdict(Counter)
with gzip.open(PROJECT/'family_annotation_long.tsv.gz','rt') as f:
 next(f)
 for line in f:
  g,kind,cog,ko,n=line.rstrip().split('\t')
  if g in needed and kind in ('exact','same_stop'):cnt[g][cog]+=int(n)
cats={}
for g,c in cnt.items():
 top=c.most_common(2)
 if len(top)==2 and top[0][1]==top[1][1]:continue
 if top[0][0] not in ('-','S',''):cats[g]=top[0][0][0]
overlap=a.index.intersection(list(cats))
assert (a.loc[overlap,'release_top_cog'].str[0]==pd.Series(cats).reindex(overlap)).all()
edges['cat']=edges.partner.map(cats)
edges['w']=edges.n_genera_adjacent/edges.n_genera
u=edges.groupby(['og','cat']).w.sum().reset_index()
u['share']=u.w/u.groupby('og').w.transform('sum')
v=u.sort_values(['og','w','cat'],ascending=[True,False,True]).drop_duplicates('og').set_index('og')
q=base.reindex(target)[['pcat','f','share']].join(v,rsuffix='_new')
q.to_csv(OUT/'updated_votes.tsv.gz',sep='\t')
out=[]
for k,(t,s) in RULES.items():
 orig=q[(q.f>=t)&(q.share>=s)]
 retained=orig[(orig.w>=t)&(orig.share_new>=s)]
 same=retained[retained.pcat==retained.cat]
 # Reconstruct each retained vote directly from edge counts, independently of groupby.
 valid=edges[edges.og.isin(orig.index)&edges.cat.notna()]
 tally=defaultdict(Counter)
 for r in valid.itertuples():tally[r.og][r.cat]+=r.n_genera_adjacent/r.n_genera
 independent=set()
 for g,c in tally.items():
  label,wt=c.most_common(1)[0]
  if wt>=t-1e-12 and wt/sum(c.values())>=s-1e-12 and label==orig.at[g,'pcat']:independent.add(g)
 assert set(same.index)==independent, set(same.index)^independent
 out.append([k,len(orig),len(retained),len(same)])
print(out)
pd.DataFrame(out,columns=['rule','original','retained','same']).to_csv(OUT/'vote_check.tsv',sep='\t',index=False)
