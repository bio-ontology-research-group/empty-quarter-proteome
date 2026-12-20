import gzip,csv,statistics as st,sys
from collections import Counter,defaultdict
from pathlib import Path
base=Path('../../../analysis')
raw=base/'revision/order/raw'
inp=base/'sorting_draft/inputs'
def rows(f):return csv.DictReader(open(f),delimiter='\t')
f='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'
m,l,v=open('../P028/panel').read().split()
def genome(g):return g.split('::')[0]
def after(g,s):
 c,i=g.rsplit('_',1)
 return c+'_'+str(int(i)+s)
def hit(s,t,k):return int(s==t and k==v)
known={r['upstream']:r for r in rows('../P258/calls.tsv') if r['family']==f and r['pair']=='1'}
assert len(known)==54
for s in (1,-1):
 r=next(r for r in rows('../P254/rows.tsv') if r['upstream'] in known and int(r['strand'])==s)
 assert after(r['upstream'],s)==r['gene'] and hit(s,s,v) and not hit(s,-s,v) and not hit(s,s,m)
print(sys.version,'pilot passed',flush=True)
label={}
for line in gzip.open(inp/'og_annot.tsv.gz','rt'):
 a=line.rstrip().split('\t')
 if a[5]!='-':label[a[0]]=a[5].split(',')
assert label[v]==['SPW'] and 'VKOR' in label[f]
V={x.encode() for x,y in label.items() if 'VKOR' in y}
B=gzip.open(raw/'strand.gz','rb').read()
def scan():
 with gzip.open(raw/'cluster.gz','rb') as lines:
  for line,b in zip(lines,B,strict=True):
   k,g=line.split()
   yield k,g,1 if b==49 else -1
D={g.decode():(k.decode(),s) for k,g,s in scan() if k in V}
F={g:s for g,(k,s) in D.items() if k==f}
assert known.keys()<=F.keys()
W={after(g,s).encode() for g,s in F.items()}
N={g.decode():(k.decode(),s) for k,g,s in scan() if g in W}
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in rows(inp/'taxonomy_r232.tsv')}
comp={r['mag_id']:float(r['completeness']) for r in rows(inp/'mag_index.tsv')}
ex=set(open(inp/'excluded_genomes.txt').read().split())
n=Counter(map(genome,F))
controls=Counter(genome(g) for g,(k,s) in D.items() if k not in (f,m,l))
seen={r['order'] for r in known.values()}
R=[]
for g,s in sorted(F.items()):
 a=genome(g);o=tax.get(a,'');j=after(g,s);k,t=N.get(j,('.',0))
 status='excluded' if a in ex else 'multi' if n[a]>1 else 'unnamed' if not o else 'ok'
 h=hit(s,t,k)
 if g in known:assert h and known[g]['gene']==j and known[g]['order']==o
 R.append(dict(gene=g,strand=s,order=o,status=status,complete=comp.get(a,-1),neighbor=j,family=k,direction=t,exact=h,edge=int(t==0),other=int(s==t and k!=v and 'SPW' in label.get(k,[])),known=int(g in known),unseen=int(o not in seen),controls=controls[a]))
with open('rows.tsv','w') as out:
 w=csv.DictWriter(out,fieldnames=R[0],delimiter='\t');w.writeheader();w.writerows(R)
print(len(F),len(n),Counter(r['status'] for r in R))
A=[r for r in R if r['status']=='ok']
assert min(r['complete'] for r in A)>=0
print('unseen',len({r['order'] for r in A if r['unseen']}),'controlled',len({r['order'] for r in A if r['unseen'] and r['controls']}))
for name,L in [('all',A),('upper',A),('observable',[r for r in A if not r['edge']]),('HQ',[r for r in A if r['complete']>=90])]:
 O=defaultdict(list)
 for r in L:O[r['order']].append(r['exact']+r['edge']*(name=='upper'))
 rates=list(map(st.mean,O.values()))
 drops=[st.mean(rates[:i]+rates[i+1:]) for i in range(len(rates))]
 print(name,len(L),{k:sum(r[k] for r in L) for k in ['exact','known','other','edge']},len(O),sum(x>0 for x in rates),st.mean(rates),min(drops),max(drops))
