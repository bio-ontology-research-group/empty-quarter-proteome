from pathlib import Path
import pandas as pd,sys
print(sys.version,pd.__version__)
base=Path('../analysis/sorting_draft')
L=pd.read_csv(base/'results/shortlist/shortlist_loci_genes.tsv.gz',sep='\t',keep_default_na=False)
T=pd.read_csv(base/'inputs/taxonomy_r232.tsv',sep='\t').set_index('genome').iloc[:,-1].str.split(';').str[3]
L=L[L.focal_family=='30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3']
def status(d,n):
 if n not in d.index:return 'unobserved'
 if d.loc[n,'strand']!=d.loc[0,'strand']:return 'opposite'
 return 'pair' if d.loc[n,'eggnog_og']=='COG4941' else 'other'
rows=[]
for (g,c,i),x in L.groupby(['genome','contig','focal_index']):
 d=x.set_index('offset')
 n=1 if d.loc[0,'strand']=='+' else -1
 assert all(d['index']==i+d.index)
 if c=='16PRr3_2017230':
  assert status(d,n)=='pair' and status(d,-n)!='pair'
  print('pilot passed')
 rows.append((g,T[g],d.loc[0,'gene'],n,status(d,n),-n in d.index,','.join(str(k) for k in range(-4,5) if k and status(d,k*n)=='pair'),d.loc[n,'eggnog_og'] if n in d.index else 'NA'))
a=pd.DataFrame(rows,columns='genome order gene direction next upstream nearby cog'.split())
p=a[a.next=='pair']
print(p.groupby('order').genome.nunique(),len(p),p.genome.nunique(),a.genome.nunique())
if p.order.nunique()<8:
 print(a.groupby(['next','upstream']).size(),a[a.next!='pair'].iloc[:,3:].to_string())
 a.to_csv('tests/P050/audit.tsv',sep='\t',index=False)
