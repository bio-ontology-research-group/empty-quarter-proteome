import gzip, csv, subprocess, tempfile
from collections import Counter
from statistics import mean
def table(path):
    return list(csv.DictReader(open(path),delimiter='\t'))
def scan(seqs):
    stream=''.join(f'>{k}\n{s}\n>rev{k}\n{s[::-1]}\n' for k,s in seqs.items())
    with tempfile.NamedTemporaryFile(dir='.') as tmp, tempfile.NamedTemporaryFile(dir='.',mode='w') as panel:
        panel.write(stream)
        panel.flush()
        subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--tblout',tmp.name,'../models',panel.name],input=stream,text=True,stdout=subprocess.DEVNULL,check=True)
        return {(l.split()[0],l.split()[2]) for l in open(tmp.name) if not l.startswith('#') and int(l.split()[17])}
pilot=table('../../P027/calls.tsv')[0]['seq']
assert scan({'a':pilot})=={('a','VKOR')}
anchor='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'
old=open('../../P028/panel').read().split()[-1]
rows=table('../../P259/rows.tsv')
known={r['order'] for r in table('../../P258/calls.tsv') if r['family']==anchor and r['pair']=='1'}
n=Counter(r['gene'].split('::')[0] for r in rows)
data=[r for r in rows if r['status']=='ok' and r['unseen']=='1']
seq={}
f=gzip.open('../members.gz','rt')
for family in f:
    k,x,y,strand,meta=next(f).strip().split(' # ')
    assert k[1:] not in seq
    seq[k[1:]]=family.strip()[1:],strand,';partial=00;' in meta,next(f).strip()
assert set(seq)=={r[key] for r in data for key in ['gene','neighbor'] if key=='gene' or r['edge']=='0'}
hits=scan({k:v[-1] for k,v in seq.items()})
print('reverse',[(k,h) for k,h in hits if k.startswith('rev')])
for r in data:
    a,b=r['gene'],r['neighbor']
    assert n[a.split('::')[0]]==1 and r['order'] not in known
    base,num=a.rsplit('_',1)
    assert b==base+'_'+str(int(num)+int(r['strand']))
    assert seq[a][:2]==(anchor,r['strand'])
    if b in seq: assert seq[b][:2]==(r['family'],r['direction'])
    r['valid']=all(k in seq and seq[k][2] and set(seq[k][-1])<=set('ACDEFGHIKLMNPQRSTVWY') for k in (a,b))
    r['hit']=int(r['valid'] and r['strand']==r['direction'] and (a,'VKOR') in hits and (b,'SPW') in hits)
    if (a,'SPW') in hits or (b,'VKOR') in hits: print('cross',a)
print(Counter((r['other'],r['hit'],r['valid'],r['edge']) for r in data))
freq=Counter(r['family'] for r in data if r['hit'])
assert old not in freq
print(freq)
def report(rows,func):
    orders={r['order'] for r in rows}
    rates=[mean(func(r) for r in rows if r['order']==o) for o in orders]
    print(len(rows),sum(map(func,rows)),len(rates),sum(bool(v) for v in rates),mean(rates), (sum(rates)-max(rates))/(len(rates)-1),(sum(rates)-min(rates))/(len(rates)-1))
for group in [data,[r for r in data if r['valid']],[r for r in data if float(r['complete'])>=90]]:
    report(group,lambda r:r['hit'])
report(data,lambda r:r['hit'] or not r['valid'])
for f,c in freq.items():
    if c==max(freq.values()): report(data,lambda r:r['hit']*(r['family']!=f))
lead=table('../calls.tsv')
assert len(lead)==len(data)
assert {r['gene']:int(r['pair']) for r in lead}=={r['gene']:r['hit'] for r in data}
