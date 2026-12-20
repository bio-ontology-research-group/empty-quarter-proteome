import gzip, re,csv,statistics,random,sys
from Bio.SeqUtils import seq1
from collections import Counter
def ordered(s):return bool(re.search('C.*C.*C..C',s))
def check(s):return s.count('C'),bool(re.search('C..C',s)),ordered(s)
s=seq1(''.join(''.join(x.split()[4:]) for x in open('../../literature/P027/3KP9.pdb') if x.startswith('SEQRES')))[:173]
assert ''.join(s[i-1] for i in [50,56,130,133])=='CSCC'
assert check(s[:55]+'C'+s[56:])==(4,True,True)
assert ordered('CCACAAC') and not ordered('CAACACC')
tax={r['genome']:r for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
ids=dict(zip(open('ids').read().split(),['M14','M30']))
rows=[]
for x in gzip.open('members.gz','rt'):
 if x.startswith('>'):
  head=x[1:].strip()
  if ' ' not in head:f=ids[head]
  continue
 gene,a,b,strand,attrs=head.split(' # ')
 g=gene.split('::')[0]
 t=tax[g]
 o,gen=[t['canonical_gtdb_r232_classification'].split(';')[j][3:] for j in (3,5)]
 s=x.strip().rstrip('*')
 assert int(b)-int(a)+1 in [3*len(s),3*len(s)+3]
 c,p,q=check(s)
 rows.append(dict(f=f,g=g,gene=gene,order=o,genus=gen,length=len(s),c=c,p=int(p),q=int(q),complete=int('partial=00' in attrs and not set(s)-set('ACDEFGHIKLMNPQRSTVWY')),hq=int(float(t['checkm_completeness'])>=90 and float(t['contamination'])<=5),seq=s))
 if 'pilot' in sys.argv:print('Reference and toy controls passed',head,s,rows[0]);quit()
assert len(set(r['gene'] for r in rows))==len(rows)
n=Counter((r['f'],r['g']) for r in rows)
rng=random.Random(27)
by={}
for f,total,carriers in [('M14',255,250),('M30',258,253)]:
 R=[r for r in rows if r['f']==f]
 print(f,len(R),len(set(r['g'] for r in R)))
 assert len(R)==total and len(set(r['g'] for r in R))==carriers
 for r in R:r['primary']=int(r['complete'] and r['hq'] and n[f,r['g']]==1)
 by[f]={r['g']:r for r in R if r['primary']}
 for flag in ['complete','primary']:
  A=[r for r in R if r[flag]]
  O=set(r['order'] for r in A if r['order'])
  print(flag,len(A),len(O),Counter(r['c'] for r in A),'length',statistics.median(r['length'] for r in A),'CxxC',sum(r['p'] for r in A),'ordered',sum(r['q'] for r in A))
  for fun in [lambda r:r['c']>=4,lambda r:r['q']]:
   m=[statistics.mean(fun(r) for r in A if r['order']==o) for o in O]
   d=[(sum(m)-v)/(len(m)-1) for v in m]
   print('order mean, deletion',statistics.mean(m),min(d),max(d))
 for r in by[f].values():
  r['null']=sum(ordered(''.join('C' if i in pos else 'A' for i in range(r['length']))) for pos in (set(rng.sample(range(r['length']),r['c'])) for _ in range(1000)))/1000
 print('expected ordered',sum(r['null'] for r in by[f].values()))
B,C=by.values()
G=sorted(B.keys()&C.keys())
H=[g for g in G if B[g]['order'] and B[g]['genus'] and min(B[g]['length'],C[g]['length'])>=.75*max(B[g]['length'],C[g]['length'])]
print('shared, eligible, orders',len(G),len(H),Counter(B[g]['order'] for g in H))
with open('calls.tsv','w') as file:
 w=csv.DictWriter(file,[k for k in rows[0] if k!='null']+['null'],delimiter='\t')
 w.writeheader();w.writerows(rows)
