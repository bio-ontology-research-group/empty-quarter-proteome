import collections as c,csv,gzip,sys
from Bio.SeqIO.FastaIO import SimpleFastaParser
import Bio
print(sys.version,Bio.__version__)
root='../../../analysis/sorting_draft/inputs/'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[2:4] for r in csv.DictReader(open(root+'taxonomy_r232.tsv'),delimiter='\t')}
bad=set(open(root+'excl_pass90.txt').read().split())
bins=c.defaultdict(list)
for r in csv.DictReader(open('../P036/calls.tsv'),delimiter='\t'):
 if r['rev']=='1':continue
 g=r['id'].split('::')[0]
 assert tax[g][1][3:]==r['order']
 bins[g].append(r)
dual={g for g,v in bins.items() if len(set(r['label'] for r in v))==2}
assert len(dual)==80
removed={tax[g][1] for g in dual}|{'o__'}
pool={g:v for g,v in bins.items() if tax[g][1] not in removed and any(r['label']=='M33' for r in v)}
den=len(set(tax[g][1] for g in pool))
def choose(exclude):
 d={}
 for g in sorted(pool,key=lambda g:(-float(pool[g][0]['quality']),pool[g][0]['id'])):
  v=pool[g]
  if g not in exclude and len(v)==1 and v[0]['complete']==v[0]['mapped']=='1':d.setdefault(tax[g][1],g)
 return d
base,strict=choose(set()),choose(bad)
print('orders',den,len(base),len(strict),'classes',len({tax[g][0] for g in base.values()}))
assert len(base)>=max(.8*den,15) and len(strict)>=10 and len({tax[g][0] for g in base.values()})>=3
seq={h.split()[0]:s.rstrip('*') for h,s in SimpleFastaParser(gzip.open('../P036/members.gz','rt')) if '#' in h}
def pair(s,sites):
 parts=sites.split(',')
 assert len(parts)==2
 for x in parts:
  i=int(x[:-5])-1
  assert s[i:i+5]==x[-5:]
 return ''.join(x[-1] for x in parts)
def score(p):return int(p in ('GE','DE'))
assert score(pair('TSLPGTSLPE','1TSLPG,6TSLPE'))==1 and not score(pair('TSLPETSLPG','1TSLPE,6TSLPG'))
r=pool[next(iter(base.values()))][0]
print('pilot',r['id'],r['sites'],pair(seq[r['id']],r['sites']))
if len(sys.argv)==1:quit()
with open('selected.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('subset class order gene pair pick'.split())
 for label,data in [('base',base),('strict',strict)]:
  vals=[]
  for o,g in data.items():
   r=pool[g][0];p=pair(seq[r['id']],r['sites'])
   w.writerow([label,tax[g][0],o,r['id'],p,r['pick']])
   vals.append((tax[g][0],p,int(r['pick'])))
  n=len(vals);a=sum(score(p) for _,p,_ in vals);b=sum(score(p[::-1]) for _,p,_ in vals)
  print(label,n,c.Counter(x[1] for x in vals),a,b,'overlap',sum(x[2] for x in vals))
  for groups in [[i for i in range(n)],[x[0] for x in vals]]:
   frac=[sum(score(p) for i,(_,p,_) in enumerate(vals) if groups[i]!=g)/(n-groups.count(g)) for g in set(groups)]
   print('omit',len(frac),min(frac),max(frac))
