import sqlite3,gzip,csv,sys
db=sqlite3.connect(':memory:')
db.execute('create table calls(i,c,d,p,a,primary key(i,c,a))')
for r in list(csv.reader(gzip.open('../analysis/revision/biology/evidence/marker_calls.tsv.gz','rt'),delimiter='\t'))[1:]:
 db.execute('insert into calls values(?,?,?,?,?)',(*r[:3],r[15],r[-1]))
for shared in (0,1):
 expected={}
 for line in open('tests/P151/groups.tsv'):
  t,c,p,n,k,*ids=line.split()
  if int(t)==shared:expected[c,p]=sorted(ids)
 q="""select c,p,group_concat(d||i,'|') from calls s where a='same_batch' and p not in ('','-','NA')
 and (?=0 or exists(select 1 from calls o where o.a='original' and o.i=s.i and o.c=s.c and o.d=s.d))
 group by c,p having count(*)>1"""
 g={(c,p):sorted(ids.split('|')) for c,p,ids in db.execute(q,(shared,))}
 assert g==expected
 for c in ['RD','RS','DS','km']:
  v=[x for (j,p),x in g.items() if j==c]
  print(shared,c,len(v),[p for (j,p),x in g.items() if j==c and x[0][0]!=x[-1][0]])
