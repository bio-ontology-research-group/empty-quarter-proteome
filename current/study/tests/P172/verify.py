import sys,pandas as pd,collections,gzip
sys.path.insert(0,'../P055')
from cohort import B,P,src
d=pd.read_csv('cases.csv')
m=d.groupby('g').filter(lambda a:a.focal.nunique()==2)
assert set(m.g)==set(open('independent/matched').read().split())
w=collections.defaultdict(dict)
for l in gzip.open(src+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if l.startswith(B):
  r=l.split('\t');w[r[1]][int(r[4])]=r
c=collections.Counter()
for r in m.query('focal==1').itertuples():
 a=w[r.g];s=a[0][8];j=1 if s=='+' else -1
 assert a[j][10]==P and a[0][9]==r.b
 assert all(a[i*j][8]==s and dom in a[i*j][16].split(',') for i,dom in enumerate(['SBP_bac_11','BPD_transp_1']+['BPD_transp_1']*r.two+['ABC_tran']))
 c[a[2*j][10] if r.two else 'single']+=1
print(c)
print(pd.crosstab(m.focal,m.two))
print(sys.version,pd.__version__)
