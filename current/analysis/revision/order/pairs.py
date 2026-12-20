"""Build the pair universe without opening the habitat data."""
import duckdb as db,pandas as pd,numpy as np,gzip
from scipy import sparse
f='../../sorting_draft/'
tax=pd.read_table(f+'inputs/taxonomy_r232.tsv').rename(columns={'genome':'mag'})
tax=tax[~tax.mag.isin(open(f+'inputs/excluded_genomes.txt').read().split())].reset_index(drop=True)
tax['m']=tax.index
fam=pd.read_table('../habitat_tests_by_family.tsv.gz',usecols=['family','n_species'])
fam['x']=fam.index
s=np.frombuffer(gzip.open('raw/strand.gz').read(),dtype='u1')
assert set(np.unique(s))=={45,49}
strand=pd.DataFrame({'i':np.arange(1,len(s)+1),'strand':s==49})
db.execute("set threads=8;set memory_limit='22GB';set temp_directory='raw/spill'")
db.execute("""create table genes as select gene,m::int m, x::int x,strand,regexp_replace(gene,'_[0-9]+$','') c,regexp_extract(gene,'_([0-9]+)$',1)::int k
from (select *,ordinality i,split_part(gene,'::',1) mag from read_csv('raw/cluster.gz',compression='gzip',delim='\t',header=false,columns={'family':'VARCHAR','gene':'VARCHAR'}) with ordinality)
join strand using(i) join tax using(mag) left join fam using(family)""")
print(db.sql("select count(*),count(x),count(distinct m) from genes"))
db.execute("""create table loci as select m,x,strand,c,k,
 (k-lag(k) over w=1 and lead(k) over w-k=1) is true flank
 from genes window w as(partition by c order by k)""")
assert not db.sql('select c,k from loci group by all having count(*)>1 limit 1').fetchall()
p=db.sql('select x,m,count(*) n,bool_and(flank) ok from loci where x is not null group by x,m').df()
assert p.groupby('x').size().reindex(fam.index,fill_value=0).eq(fam.family.map(pd.read_table('results/counts.tsv.gz').set_index('family').carriers)).all()
print(p[p.x.isin(fam[fam.family.str.endswith(('360159_21','360159_20'))].index)].groupby('x').agg({'n':['size','sum'],'ok':'sum'}))
q=fam[fam.family.str.endswith(('360159_21','360159_20'))]
w=db.sql('select mag,family,gene,strand,k from genes join q using(x) join tax using(m)').df()
w.to_csv('results/two.tsv',sep='\t',index=False)
p=p[p.ok & p.n.eq(1)]
db.execute('create table singlecopy as select l.* from loci l semi join p using(x,m)')
links=db.sql("""select a.m,least(a.x,b.x) x,greatest(a.x,b.x) y,
case when a.strand!=b.strand then 0 when a.strand=(a.x<b.x) then 1 else 2 end dir
from singlecopy a join singlecopy b on a.c=b.c and a.k+1=b.k""").df()
print(len(links))
shape=(len(fam),len(tax))
def matrix(d,v):return sparse.csr_matrix((v,(d.x,d.m)),shape=shape)
ok=matrix(p,np.ones(len(p),dtype=bool))
idx=db.sql('select x,y from links group by x,y having count(*)>=10 order by x,y').df()
print(len(idx))
both=ok[idx.x.values].multiply(ok[idx.y.values]).tocoo()
ids=idx.iloc[both.row].reset_index(drop=True)
ids['m']=both.col
both=ids.merge(links,how='left',on=['x','y','m'],validate='1:1')
both['dir']=both.dir.fillna(-1).astype(int)
both=both[ (both.dir<0).groupby([both.x,both.y]).transform('sum')>=10 ]
print(len(both),both[['x','y']].drop_duplicates().shape)
both.to_parquet('raw/both.parquet',index=False,engine='pyarrow')
