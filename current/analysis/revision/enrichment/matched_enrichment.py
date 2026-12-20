#!/usr/bin/env python3
"""Descriptive matched resampling after exact carrier-set collapse."""
import argparse, csv, gzip, json, re
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--review',required=True,type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--draws',type=int,default=10000);p.add_argument('--seed',type=int,default=40918);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
r=a.review; res=r/'sorting_draft/results';ann=pd.read_csv(res/'habitat_tests_by_family.tsv.gz',sep='\t',usecols=['family','t_km','q_km','n_species','pfam','desc']);ann=ann[ann.t_km.notna() & ann.q_km.notna()].copy();ann=ann.set_index('family');assert ann.index.is_unique
calls=pd.read_csv(r/'revision/biology/evidence/marker_calls.tsv.gz',sep='\t',usecols=['family','analysis','variable','direction']);east=set(calls.loc[(calls.analysis=='original')&(calls.variable=='km')&(calls.direction=='+'),'family']);assert len(east)==289 and east <= set(ann.index)
patterns=pd.read_csv(r/'revision/biology/evidence/reported_function_groups.tsv',sep='\t',keep_default_na=False)[['function','pattern']];patterns=patterns[patterns.pattern.ne('')].copy();patterns.loc[patterns.function=='DUF421','pattern']=r'\bDUF421\b';compiled=[re.compile(x) for x in patterns.pattern]
needed=set(ann.index);groups=defaultdict(list)
with gzip.open(r/'sorting_draft/inputs/og_by_species.tsv.gz','rt') as f:
 for line in f:
  family,_,members=line.rstrip('\n').split('\t',2)
  if family in needed:groups[tuple(sorted(set(members.split(','))))].append(family)
found={x for vals in groups.values() for x in vals}; assert found==needed,(len(needed),len(found),len(needed-found))
records=[]
for carriers,fs in groups.items():
 mask=np.zeros(len(compiled),dtype=bool)
 for fam in fs:
  row=ann.loc[fam];text=str(row.pfam if pd.notna(row.pfam) else '')+' | '+str(row.desc if pd.notna(row.desc) else '')
  mask |= np.fromiter((bool(x.search(text)) for x in compiled),dtype=bool,count=len(compiled))
 # Observed group classification is based exclusively on its eastern members.
 obs=np.zeros(len(compiled),dtype=bool)
 for fam in fs:
  if fam not in east:continue
  row=ann.loc[fam];text=str(row.pfam if pd.notna(row.pfam) else '')+' | '+str(row.desc if pd.notna(row.desc) else '')
  obs |= np.fromiter((bool(x.search(text)) for x in compiled),dtype=bool,count=len(compiled))
 records.append((len(carriers),fs,mask,obs,any(f in east for f in fs)))
# Use group-wide annotation for random groups as for observed group-wide annotations;
# adjust observed to group-wide annotations so classification is symmetric and avoids selection bias.
counts=np.array([v[0] for v in records]); labels=np.stack([v[2] for v in records]);selected=np.array([v[4] for v in records]);bins=np.digitize(counts,[30,50,100,200,400,800,1600]);rng=np.random.default_rng(a.seed)
obs=labels[selected].sum(axis=0); draws=np.zeros((a.draws,labels.shape[1]),dtype=np.int32)
for b in np.unique(bins[selected]):
 pool=np.flatnonzero(bins==b); n=int(((bins==b)&selected).sum());assert len(pool)>=n
 # independently resample distinct carrier sets within each bin
 for i in range(a.draws):draws[i]+=labels[rng.choice(pool,n,replace=False)].sum(axis=0)
output=pd.DataFrame({'function':patterns.function,'observed_groups':obs,'expected_mean':draws.mean(axis=0),'random_2_5':np.quantile(draws,.025,axis=0),'random_97_5':np.quantile(draws,.975,axis=0),'empirical_upper_tail':(1+(draws>=obs).sum(axis=0))/(a.draws+1),'marker_family_hits':[sum(bool(pat.search(str(ann.loc[f,'pfam'])+' | '+str(ann.loc[f,'desc']))) for f in east) for pat in compiled]})
output.to_csv(a.out/'results.tsv',sep='\t',index=False)
with (a.out/'groups.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['group_id','carrier_count','family_count','east_marker_count','families']);
 for i,(n,fs,mask,obs_mask,sel) in enumerate(records):w.writerow([i,n,len(fs),sum(f in east for f in fs),','.join(fs)])
summary={'testable_families':len(needed),'testable_carrier_groups':len(records),'eastern_marker_families':len(east),'eastern_carrier_groups':int(selected.sum()),'draws':a.draws,'seed':a.seed,'bins':{str(int(b)):{'population_groups':int((bins==b).sum()),'eastern_groups':int(((bins==b)&selected).sum())} for b in np.unique(bins)}}
(a.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2));print(output.to_string(index=False))
