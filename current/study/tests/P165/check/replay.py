"""Run from any directory. SQLite cross-check using signed index joins."""
import csv, gzip, sqlite3
from pathlib import Path
p=Path(__file__).resolve().parents[1]
db=sqlite3.connect(':memory:')
q=db.execute
def table(path):
    with open(path) as f:
        next(f)
        yield from csv.reader(f,delimiter='\t')
q('create table pop(g text primary key, s, ord, hq)')
db.executemany('insert into pop values(?,?,?,?)',
  ((g,s,o,int(float(c)>=90 and float(t)<=5)) for g,s,o,c,t,_,x,_,keep in table(p.parent/'P105/model.tsv') if x=='0' and keep=='True'))
gens=sorted(g for g, in q('select g from pop'))
assert len(gens)==3148 and gens==sorted((p/'ids').read_text().split())
assert gens==sorted(g for g,n in map(str.split,(p/'coverage').read_text().splitlines()) if int(n)>0)
assert not q("select s from pop group by s having count(distinct nullif(ord,'missing'))>1 or min(ord)=''").fetchall()
q('create table calls(g,t,i integer,d,f,k,prod,primary key(g,t,i))')
def rows(path):
    with gzip.open(path,'rt') as f:
        for line in f:
            r=line.rstrip('\n').split('\t')
            yield r[0],r[1],int(r[2]),r[5],r[7],r[13],r[10]
db.executemany('insert into calls values(?,?,?,?,?,?,?)',rows(p/'bins.gz'))
assert not q("select g from calls where g not in (select g from pop) or d not in ('+','-')").fetchone()
q("""create view hits as select c.g,c.f,c.d from calls c
 join calls b on (b.g,b.t,b.d,b.i)=(c.g,c.t,c.d,c.i+iif(c.d='+',-1,1))
 join calls a on (a.g,a.t,a.d,a.i)=(c.g,c.t,c.d,c.i+iif(c.d='+',-2,2))
 where a.k='ko:K06718' and b.k='ko:K00836' and c.k='ko:K06720'""")
for d,seq,expected in [('+','ABC',1),('-','CBA',1),('+','BAC',0),('-','CAB',0)]:
    db.executemany("insert into calls values('toy','t',?,?,'f',?,'')",((i,d,'ko:'+('K06718','K00836','K06720')['ABC'.index(k)]) for i,k in enumerate(seq)))
    assert q("select count(*) from hits where g='toy'").fetchone()==(expected,)
    q("delete from calls where g='toy'")
q("""create table census as with annotation as (
 select g,sum(instr(','||k||',',',ko:K06720,')>0) nc,
 sum(instr(lower(prod),'ectoine synthase')>0) np from calls group by g),
 fam as (select g,min(f) f,count(distinct f) nf from hits group by g)
 select pop.*,coalesce(nc,0) c,coalesce(np,0) pr,f,nf,
 case when nf=1 and f not in ('','-') then 1 when nc is null or nc+np=0 then 0 end x
 from pop left join annotation using(g) left join fam using(g)""")
overlap=set(gens).intersection((p.parent/'P108/ids').read_text().split())
assert overlap
prior=sorted(r for r in rows(p.parent/'P108/bins.gz') if r[0] in overlap and
    ('ectoine synthase' in r[-1].lower() or set(r[-2].split(',')) & {'ko:K06718','ko:K00836','ko:K06720'}))
assert prior==sorted(r for r in q('select * from calls') if r[0] in overlap)
print('P108 matching bins and rows',len(overlap),len(prior))
print('hits by strand',q('select d,count(*) from hits group by d').fetchall())
print('ambiguous',q('select count(*) from census where nf>0 and x is null').fetchone())
top=q('select f from census where x=1 group by f order by count(*) desc,f limit 1').fetchone()
for scope,args in [('1',()),('hq=1',()),('f is not ?',top or (None,))]:
    print(scope)
    print('all, C, product only, case, control, unresolved',q('select count(*),sum(c>0),sum(c=0 and pr>0),sum(x=1),sum(x=0),sum(x is null) from census where '+scope,args).fetchone())
    fam=q("select f,count(*),count(distinct nullif(ord,'missing')) from census where x=1 and "+scope+' group by f order by 2 desc,1',args).fetchall()
    print('families, qualifying, top ten',len(fam),sum(n>=10 and m>=3 for _,n,m in fam),fam[:10])
    print('mixed strata and orders',q("select count(*),count(distinct nullif(ord,'missing')) from (select s,ord from census where "+scope+' group by s,ord having count(distinct x)=2)',args).fetchone())
expected=sorted(q("select g,case x when 1 then f when 0 then 'none' else '?' end from census"))
assert expected==sorted((r[0],r[-1]) for r in table(p/'census.tsv'))
print('All assignments match the lead census.')
