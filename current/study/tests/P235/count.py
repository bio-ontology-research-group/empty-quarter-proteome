import pandas as pd,platform
print(platform.python_version(),pd.__version__)
N='S20PRr1__single_SemiBin_96::S20PRr1_907011_39'
H='F41Dr3__self_SemiBin_259::F41Dr3_590547_2'
def call(s,l,r):
 a,b=(l,r) if s=='+' else (r,l)
 return ('N' if b==(N,s) else '')+('H' if a==(H,'-' if s=='+' else '+') else '') or 'other'
assert call('-', (N,'-'),(H,'+'))=='NH'
assert call('+',(H,'+'),(N,'-'))=='other'
path='../../../analysis/sorting_draft/'
x=pd.read_table(path+'results/shortlist/shortlist_loci_genes.tsv.gz',keep_default_na=False)
x=x[x.focal_family=='58Sr1__single_SemiBin_123::58Sr1_980504_63']
w={}
for _,u in x.groupby(['genome','contig','focal_index']):
 t=u.set_index('offset')
 assert t.index.is_unique and (t['index']-t.focal_index==t.index).all()
 p={i:(r.family,r.strand) for i,r in t.iterrows()}
 valid=all(i in p and p[i][1] in ('+','-') and p[i][0] not in ('','-','NA') for i in [-1,0,1])
 y=call(p[0][1],p[-1],p[1]) if valid else '?'
 f={p[i][0] for i in (-1,1) if i in p}
 w[t.at[0,'gene']]=(y if valid and {-2,2}<=p.keys() else '?',N in f,H in f,y)
assert [w['V47PRr1__single_SemiBin_73::V47PRr1_'+i][0] for i in ['540628_9','2096484_5']]==['N','H']
d=pd.concat(pd.read_table('../P046/'+str(i)+'.tsv',keep_default_na=False) for i in [0,1,-1]).reset_index(drop=True)
assert set(d.gene)==set(w) and (d.groupby('genome').gene.transform('size')==d.copies).all()
tax=pd.read_table(path+'inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
s=pd.read_table('../P234/scores.tsv')
ex=set(s.qo)|set(s.ro)
print(sorted(ex))
a=d[d.copies==1].copy()
print(len(a))
a=a[(~a.flag)&(a.pair!='?')&a.genome.map(tax).str.startswith('d__Bacteria;')&~a.order.isin(['','NA'])].copy()
assert ('o__'+a.order==a.genome.map(tax).str.split(';').str[3]).all()
a['held']=~('o__'+a.order).isin(ex)
a[['type','nearN','nearH','triplet']]=[list(w[g]) for g in a.gene]
a.to_csv('counts.tsv',sep='\t',index=False)
for k,g in a.groupby('held'):
 t=pd.crosstab(g.order,g.type).reindex(columns=['N','H','NH','other','?'],fill_value=0)
 print(k,len(g),len(t),t.sum(),g[g.type!='?'][['nearN','nearH']].sum(),g.triplet.value_counts())
 print(t[t.N+t.H+t.NH>0])
 print('mixed, upper',((t.N>0)&(t.H>0)).sum(),(((t.N==0).astype(int)+(t.H==0).astype(int))<=t['?']).sum())
