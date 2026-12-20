from pathlib import Path
import csv,sqlite3
d=Path('../analysis/sorting_draft/inputs')
def read(p):return csv.DictReader(open(p),delimiter='\t')
A={x['gene'].split('::')[0] for x in read('tests/P259/rows.tsv')}
B={x['g'] for x in read('tests/P027/calls.tsv') if x['f']=='M14'}
ex=set((d/'excluded_genomes.txt').read_text().split())
con=sqlite3.connect(':memory:')
con.execute('create table t(id text primary key,h int,a int,b int,o text,f text,g text)')
for x in read(d/'taxonomy_r232.tsv'):
 k=x['genome']
 if k in ex:continue
 r=x['canonical_gtdb_r232_classification'].split(';')
 con.execute('insert into t values(?,?,?,?,?,?,?)',(k,float(x['checkm_completeness'])>=90 and float(x['contamination'])<5,k in A,k in B,*[';'.join(r[:i]) if r[i-1][3:] else None for i in [4,5,6]]))
assert con.execute('select count(*),sum(a),sum(b) from t').fetchone()==(5437,len(A-ex),len(B-ex))
print('joint',list(con.execute('select * from t where a*b')))
for h in [0,1]:
 for level in ["'all'",'o','f','g']:
  q=f"""with c as (select {level} as label,o,count(*) as n,sum(a) as x,sum(b) as y,sum(a*b) as z from t where h>={h} and {level} is not null group by label)
  select count(*),sum(n),sum(x),sum(y),sum(z),sum(1.0*x*y/n),sum(x*y>0),sum(x>0 and y>0 and x<n and y<n),count(distinct case when x>0 and y>0 and x<n and y<n then o end),sum(case when x<n and y<n then 1.0*x*y/n else 0 end) from c"""
  print(h,level,con.execute(q).fetchone())
  if level=='g':
   prefix=q.split('\n')[0]
   print(list(con.execute(prefix+'select label,n,x,y,z from c where x*y')))
   print(con.execute(prefix+'select sum(e)-max(e),sum(e)-min(e) from (select o,sum(1.0*x*y/n) e from c group by o)').fetchone())
