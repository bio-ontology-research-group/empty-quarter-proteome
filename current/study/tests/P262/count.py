import csv,gzip,statistics as st,sys
from collections import Counter
from pathlib import Path
def rows(f):return csv.DictReader(open(f),delimiter='\t')
def few(a,b):return (a+b).count('C')<4
assert few('CAC','C') and not few('CC','ACC') and not few('CC','CCA')
print(sys.version,'pilot passed')
tax={r['genome']:r for r in rows('../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
G=set();O=set()
w=csv.writer(open('tests/P262/pairs.tsv','w'),delimiter='\t')
w.writerow('source order v s lenV lenS cV cS few hq'.split())
for p,n in [(258,54),(260,26)]:
 d=Path('tests/P'+str(p))
 seq={}
 with gzip.open(d/'members.gz','rt') as f:
  for l in f:
   if ' # ' in l:
    i,a,b,t,z=l[1:].split(' # ')
    seq[i]=next(f).strip(),int(t),'partial=00' in z
 hits={(x.split()[0],x.split()[3]) for x in open(d/'domains') if not x.startswith('#')}
 R=[]
 for r in rows(d/'calls.tsv'):
  if r['pair']!='1':continue
  if p==258:
   if r['group']!='rows' or not r['family'].endswith('::F31Dr2_574798_2'):continue
   v,s=r['upstream'],r['gene']
  else:v,s=r['gene'],r['neighbor']
  a,t,q=seq[v];b,u,h=seq[s]
  assert t==u and q and h and set(a+b)<=set('ACDEFGHIKLMNPQRSTVWY')
  assert (v,'VKOR') in hits and (s,'SPW') in hits
  c,k=v.rsplit('_',1)
  assert s==c+'_'+str(int(k)+t)
  g=v.split('::')[0];o=r['order']
  assert g not in G and o and o not in O
  G.add(g);z=tax[g]
  assert z['canonical_gtdb_r232_classification'].split(';')[3]=='o__'+o
  hq=float(z['checkm_completeness'])>=90 and float(z['contamination'])<=5
  assert few(a,b)==few(a[::-1],b[::-1])
  R.append((o,v,s,len(a),len(b),a.count('C'),b.count('C'),int(few(a,b)),int(hq)))
 assert len(R)==n
 w.writerows((p,*x) for x in R)
 O.update(x[0] for x in R)
 print(p,Counter(x[5:7] for x in R),[st.median(x[i] for x in R) for i in [3,4]])
 for A in [R,[x for x in R if x[-1]]]:
  m={o:st.mean(x[-2] for x in A if x[0]==o) for o in set(x[0] for x in A)}
  L=[st.mean(y for i,y in m.items() if i!=o) for o in m]
  print(sum(x[-2] for x in A),len(A),len(m),st.mean(m.values()),min(L),max(L))
