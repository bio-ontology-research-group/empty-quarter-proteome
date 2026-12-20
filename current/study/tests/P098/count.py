import gzip,sys,pandas as pd
from Bio import SeqIO
import Bio
print(sys.version,pd.__version__,Bio.__version__)
def pattern(a,b,c):
 return ('R' if a!=c else 'F')+('R' if b!=c else 'F')+'F'
assert pattern('-','+','+')==pattern('+','-','-')=='RFF'
assert pattern('+','+','+')=='FFF' and pattern('-','+','-')=='FRF'
print('mirror and negatives passed')
l=pd.read_csv('../P059/loci',sep='\t')
t=pd.read_csv('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',sep='\t').set_index('genome')
raw=SeqIO.to_dict(SeqIO.parse(gzip.open('../P059/members.gz','rt'),'fasta'))
out=[]
for (g,c,n),a in l.groupby(['genome','contig','focal_index']):
 w=a.set_index('offset')
 z=w.loc[0];k=-1 if z.strand=='+' else 1
 if k not in w.index or 2*k not in w.index:continue
 h,b=w.loc[2*k],w.loc[k]
 if not any(x.startswith(('HTH_','TetR_N')) for x in h.pfam.split(',')):continue
 case=h.pfam=='HTH_20,HTH_5,Rhodanese' and b.pfam=='Lactamase_B,Rhodanese'
 good=True
 for r in (h,b,z):
  s=raw[r.gene];p=s.description.split()
  assert (int(p[2]),int(p[4]),int(p[6]))==(r.start,r.end,{'+':1,'-':-1}[r.strand])
  good &= 'partial=00' in s.description and not set(str(s.seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY')
 u=t.loc[g]
 out.append([g,u.canonical_gtdb_r232_classification.split(';')[3][3:],u.checkm_completeness>=90 and u.contamination<=5,z.gene,z.strand,case,good,pattern(h.strand,b.strand,z.strand)])
d=pd.DataFrame(out,columns='genome order quality id strand target complete pattern'.split())
d.to_csv('counts.tsv',sep='\t',index=False)
print(d.groupby(['target','complete']).size())
d=d[d.complete]
p=pd.read_csv('../P059/pairs.tsv',sep='\t')
assert set(d[d.target].id)==set(p[p.complete].transporter)
for x in [d,d[d.quality],d[d.pattern.str[1]=='F']]:
 print(x.groupby(['target','pattern','strand']).size())
 y=x[x.order!='']
 print(y.groupby(['target','pattern']).agg({'id':'size','genome':'nunique','order':'nunique'}))
 shared=set(y[y.target].order)&set(y[~y.target].order)
 print(len(shared),sorted(shared),y[y.order.isin(shared)].groupby('target').genome.nunique())
print(pd.crosstab(d[d.target].order,d[d.target].pattern))
