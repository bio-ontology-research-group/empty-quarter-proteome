import gzip,sys,pandas as pd
D=pd.read_table('../P053/targets').set_index('gene_n')
B=pd.read_csv('../P052/bins.gz',sep='\t',header=None,usecols=[0,1,2,3,4,5,6,7,11,14],keep_default_na=False)
B.columns='g contig i start end strand gene family cog pf'.split()
def nxt(i,s):return i+(1 if s=='+' else -1)
assert nxt(2,'-')==1 and nxt(2,'+')!=1
S={l.split()[0][1:] for l in gzip.open('../P053/members.gz','rt') if l.startswith('>') and 'partial=' in l}
B=B[B.g.isin(D.g)&B.cog.eq('COG4941')].copy()
assert len(B)==235
B['n']=(B.end-B.start+1)//3-1
B['rank']=B.gene.map(D.f)
B['archive']=B.gene.isin(S)
B['next']=[nxt(i,s) for i,s in zip(B.i,B.strand)]
if 'pilot' in sys.argv:B=B[B.g==D.g.iloc[0]]
T=B.merge(B,left_on=['g','contig','strand','next'],right_on=['g','contig','strand','i'])
T['gap']=T[['start_x','start_y']].max(axis=1)-T[['end_x','end_y']].min(axis=1)-1
print(T.to_string(index=False))
if 'pilot' not in sys.argv:
 T.to_csv('pairs',sep='\t',index=False)
 pd.concat([T.loc[~T['archive_'+i],'family_'+i] for i in 'xy']).drop_duplicates().to_csv('ids',header=False,index=False)
