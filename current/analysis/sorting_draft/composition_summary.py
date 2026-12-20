#!/usr/bin/env python3
"""Aggregate catalogue protein composition by annotated family class."""
import sys
import pandas as pd
import numpy as np
D,OUT=sys.argv[1:]
A=pd.read_csv(f'{D}/og_annot.tsv.gz',sep='\t',dtype=str).fillna('-')
A.columns=['og','dark','n_genera','cog','ko','pfam','desc0','desc'];A=A.set_index('og')
A['class']=np.where(A.dark=='1','no database match',np.where(A.cog.isin(['-','','S'])&(A.ko=='-'),'match, no function','known function'))
C=pd.read_csv(f'{D}/og_composition.tsv.gz',sep='\t').set_index('og').join(A[['class']])
C['class']=C['class'].where(C['class'].notna(),pd.Series(np.where(C.dark==1,'no database match','single-genus, not classified'),index=C.index))
G=C.groupby('class')[['n_prot','n_hydrophilin_like']].sum();G['share_pct']=100*G.n_hydrophilin_like/G.n_prot
G.to_csv(OUT,sep='\t',float_format='%.6g')
print(G.to_string())
