from pathlib import Path
import pandas as pd,sys,gzip
print(sys.version,pd.__version__)
def mixed(x,match=True):
 keys=['genus']+['F']*match
 return x[x.groupby(keys).S.transform('nunique')==2]
toy=pd.DataFrame(dict(genus=['a','a','b'],F=[0,1,1],S=[0,1,0]))
assert mixed(toy).empty and len(mixed(toy,False))==2
toy.loc[0,'F']=1
assert len(mixed(toy))==2
d=Path('../analysis/sorting_draft/inputs')
t=pd.read_table(d/'taxonomy_r232.tsv',index_col=0).drop(Path(d/'excluded_genomes.txt').read_text().split(),errors='ignore')
assert len(t)==5437
q=pd.read_table(d/'q4_species_pref.tsv',usecols=lambda c:c.endswith('_nsite') or c=='mag',index_col='mag')
x=t.join(q,validate='1:1')
tax=x.canonical_gtdb_r232_classification
x['genus']=tax.str.rsplit(';',n=1).str[0]
x['order']=tax.str.split(';').str[:4].str.join(';')
a,b,c=Path('tests/P028/panel').read_text().split()
ids={a:'M',c:'S','F31Dr2__self_SemiBin_169::F31Dr2_574798_2':'F'}
for line in gzip.open(d/'og_by_species.tsv.gz','rt'):
 k,_,s=line.strip().split('\t')
 if k in ids:x[ids[k]]=x.index.isin(s.split(','))
def report(x):print(len(x),x.S.sum(),(x.S&x.F).sum(),x.genus.nunique(),x.order.nunique())
print('species SPW joint genera orders')
report(x)
for mask in [~x.M,x.km_all_nsite>=10,(x.km_odd_nsite>=5)&(x.km_even_nsite>=5),~x.genus.str.endswith('g__')]:
 x=x.loc[mask.loc[x.index]]
 report(x)
report(mixed(x,False))
z=mixed(x)
report(z)
z[['genus','order','S','F']].sort_index().to_csv('tests/P265/matches.tsv',sep='\t')
print(z.groupby(['genus','F']).S.agg(['sum','size']))
