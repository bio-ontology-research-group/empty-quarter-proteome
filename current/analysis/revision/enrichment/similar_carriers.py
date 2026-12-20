#!/usr/bin/env python3
"""Sensitivity: collapse carrier sets connected by Jaccard >= 0.8 in each matched draw."""
import argparse,gzip,re
from collections import defaultdict
from pathlib import Path
import numpy as np,pandas as pd
p=argparse.ArgumentParser();p.add_argument('--review',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--draws',type=int,default=500);p.add_argument('--seed',type=int,default=40918);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);r=a.review
ann=pd.read_csv(r/'sorting_draft/results/habitat_tests_by_family.tsv.gz',sep='\t',usecols=['family','t_km','q_km','pfam','desc']).dropna(subset=['t_km','q_km']).set_index('family');families=list(ann.index);ix={f:i for i,f in enumerate(families)}
calls=pd.read_csv(r/'revision/biology/evidence/marker_calls.tsv.gz',sep='\t');east=set(calls.loc[(calls.analysis=='original')&(calls.variable=='km')&(calls.direction=='+'),'family']);target=np.array([ix[f] for f in sorted(east)])
patterns=pd.read_csv(r/'revision/biology/evidence/reported_function_groups.tsv',sep='\t',keep_default_na=False);patterns=patterns[patterns.pattern.ne('')].copy();patterns.loc[patterns.function=='DUF421','pattern']=r'\bDUF421\b';compiled=[re.compile(x) for x in patterns.pattern]
labels=np.array([[bool(p.search((row.pfam if isinstance(row.pfam,str) else '')+' | '+(row.desc if isinstance(row.desc,str) else ''))) for p in compiled] for row in ann.itertuples()],dtype=bool)
carriers=[None]*len(families);genomes={}
with gzip.open(r/'sorting_draft/inputs/og_by_species.tsv.gz','rt') as f:
 for line in f:
  fam,_,s=line.rstrip('\n').split('\t',2)
  if fam not in ix:continue
  val=0
  for x in set(s.split(',')):
   if x not in genomes:genomes[x]=len(genomes)
   val|=1<<genomes[x]
  carriers[ix[fam]]=val
assert all(x is not None for x in carriers)
counts=np.array([x.bit_count() for x in carriers]);bins=np.digitize(counts,[30,50,100,200,400,800,1600]);pools={b:np.flatnonzero(bins==b) for b in np.unique(bins)};rng=np.random.default_rng(a.seed)
def collapse(indices):
 ordered=sorted(indices,key=lambda x:counts[x]);parent=list(range(len(ordered)))
 def root(x):
  while x!=parent[x]:parent[x]=parent[parent[x]];x=parent[x]
  return x
 for i,x in enumerate(ordered):
  for j in range(i+1,len(ordered)):
   y=ordered[j]
   if counts[x]<.8*counts[y]:break
   inter=(carriers[x]&carriers[y]).bit_count()
   if inter>=.8*(counts[x]+counts[y]-inter):parent[root(j)]=root(i)
 grouped=defaultdict(list)
 for i,x in enumerate(ordered):grouped[root(i)].append(x)
 matrix=np.array([labels[v].any(axis=0) for v in grouped.values()]);return matrix.sum(axis=0),len(grouped),list(grouped.values())
obs,n,groups=collapse(target);draw=np.zeros((a.draws,len(compiled)));ng=[]
for i in range(a.draws):
 sample=np.concatenate([rng.choice(pools[b],int((bins[target]==b).sum()),replace=False) for b in np.unique(bins[target])]);c,k,_=collapse(sample);draw[i]=c/k;ng.append(k)
res=pd.DataFrame({'function':patterns.function,'observed_groups':obs,'observed_fraction':obs/n,'random_mean_fraction':draw.mean(axis=0),'random_2_5':np.quantile(draw,.025,axis=0),'random_97_5':np.quantile(draw,.975,axis=0),'upper_tail':(1+(draw>=obs/n).sum(axis=0))/(a.draws+1)});res.to_csv(a.out/'similar_carrier_results.tsv',sep='\t',index=False)
with (a.out/'similar_eastern_groups.tsv').open('w') as f:
 f.write('group\tmember_count\tfamilies\n')
 for i,g in enumerate(groups):f.write(f'{i}\t{len(g)}\t'+','.join(families[j] for j in g)+'\n')
print('marker families',len(target),'collapsed groups',n,'random mean groups',np.mean(ng),'range',min(ng),max(ng));print(res.to_string(index=False))
