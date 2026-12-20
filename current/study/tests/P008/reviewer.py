"""Independent census. Run from tests/P008 after ng.tsv closes."""
from pathlib import Path
import sqlite3
import csv
db=sqlite3.connect(':memory:')
db.executescript("""
create table family(f text primary key);
create table member(f text references family, q text primary key, include int);
create table candidate(t text primary key);
create table hit(q text references member,t text,g text);
create view raw as select distinct f,t,g from hit join member using(q);
create view kept as select * from raw where t in
(select t from raw group by t having count(distinct f)=1)
and (f,g) in (select f,g from raw group by f,g having count(distinct t)=1);
""")
db.execute('pragma foreign_keys=on')
db.execute("insert into family values ('a'),('b')")
db.execute("insert into member values ('a','1',1),('a','2',1),('b','3',1)")
db.execute("""insert into hit values ('1','x','A'),('2','x','A'),('1','y','B'),('1','z','B'),('1','w','C'),('3','w','C')""")
assert db.execute('select * from kept').fetchall()==[('a','x','A')]
db.rollback()
db.executemany('insert into family values (?)',[(line,) for line in Path('ids').read_text().splitlines()])
db.executemany('insert into member values (?,?,?)',csv.reader(open('map.tsv'),delimiter='\t'))
db.executemany('insert into candidate values (?)',[(line,) for line in Path('matched.ids').read_text().splitlines()])
def keys(fn):
    for line in open(fn):
        if line.startswith('>'):
            yield line[1:].strip()
assert set(keys('eq.fa'))=={q for q, in db.execute('select q from member where include=1')}
targets=set(keys('ng.fa'))
assert {t for t, in db.execute('select t from candidate')} <= targets
print(len(targets),len({t.split(':')[0] for t in targets}))
assert Path("run.log").read_text().count("queries aligned") >= 2, "verify completed search log"
for q,t,p,x,y,e,b in csv.reader(open('ng.tsv'),delimiter='\t'):
    assert t in targets and float(p)>=50 and min(float(x),float(y))>=80 and float(e)<=1e-5
    db.execute('insert into hit values (?,?,?)',(q,t,t.split(':')[0]))
for source in ('raw','kept'):
    rows=db.execute(f"""select f,count(distinct g),count(distinct t),count(distinct candidate.t)
        from family left join {source} using(f) left join candidate using(t)
        group by f order by 2 desc,1""").fetchall()
    assert len(rows)==117
    print(source, sum(r[1]>0 for r in rows),max(r[1] for r in rows),sum(r[3] for r in rows))
    diffs=[]
    for row in rows:
        if row[1]>=12 or row[3]:print(*row)
    print(">=12",sum(r[1]>=12 for r in rows))
    archive={r['family']:r for r in csv.DictReader(open('counts.tsv'),delimiter='\t')}
    for f,g,t,n in rows:
        rec=archive[f]
        if g!=int(rec['genomes' if source=='raw' else 'single']): diffs.append((f,g,rec['single']))
        assert n==int(rec['raw_overlap' if source=='raw' else 'single_overlap'])
        if source=='raw':assert t==int(rec['hits'])
    print('Differences from sequential filtering',diffs)
import re,math,collections
base=Path('../../../analysis/revision/discovery')
names={}
for rec in csv.DictReader(open(base/'results/negev.tsv'),delimiter='\t'):
    match=re.fullmatch(r'uncultured ([A-Z][a-z]+) sp\.',rec['scientific_name'])
    if match:names[rec['accession']]=match.group(1)
print(len(names),len(set(names.values())))
families=collections.defaultdict(dict)
for f,t,g in db.execute('select f,t,g from kept'):
    if g in names:families[f][t]=names[g]
winners=[f for f,d in families.items() if len(set(d.values()))>=12]
print(winners)
winner,=winners
chosen=families[winner]
ctrl={t:(gen,int(z),int(n),int(s)) for t,gen,z,n,s in (line.split() for line in open('controls.txt') if not line.startswith('target'))}
assert {t:c[0] for t,c in ctrl.items()}==chosen
exclude={t for t, in db.execute('select distinct t from hit')}
index=collections.Counter()
calls={}
for row in csv.DictReader(open(base/'raw/cds.tsv'),delimiter='\t'):
    ct=row['ct']
    index[ct]+=1
    t=ct+'_'+str(index[ct])
    if t in targets:
        assert row['full']=='1' and row['hasX']=='0'
        calls[t]=int(row['length']),float(row['gc']),int(row['hydro'])
assert len(calls)==len(targets)
passed=set()
for t,gen in chosen.items():
    l,c,z=calls[t]
    n=sum(1 for u,(L,C,Z) in calls.items() if u.startswith(t.split(':')[0]+':') and u not in exclude and Z==z and (math.log(L/l)*5)**2+((C-c)*25)**2<=2.25)
    print(t,gen,z,n,ctrl[t])
    assert (gen,z,n)==ctrl[t][:3]
    if n:passed.add(gen)
print(len(passed),set(chosen.values())-passed)
