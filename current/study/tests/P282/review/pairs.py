import re,gzip,csv,collections
from fractions import Fraction
from itertools import groupby
def fasta(lines):
 groups=groupby(lines,key=lambda l:l.startswith('>'))
 for _,hdr in groups:
  h=next(hdr)[1:].strip()
  yield h,''.join(next(groups)[1]).replace('\n','').removesuffix('*')
pool=collections.defaultdict(list)
data={}
for h,s in fasta(gzip.open('../members.gz','rt')):
 if not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',s):continue
 i=h.split()[0]
 k=i.split('::')[0],h.split(' # ')[3],re.search('partial=(..)',h)[1]
 data[i]=s,len(s),len(re.findall('[AILMFWVY]',s)),k
 pool[k].append(i)
rows={r['gene']:r for r in csv.DictReader(open('../pairs.tsv'),delimiter='\t')}
pairs={}
for i,r in rows.items():
 s,n,h,k=data[i]
 assert r['genome']==k[0] and r['flag']==k[2] and int(r['length'])==n
 candidates=[]
 for j in pool[k]:
  _,m,b,_=data[j]
  if 4*abs(n-m)>n or 10*abs(h*m-b*n)>n*m or i.rpartition('_')[0]==j.rpartition('_')[0]:continue
  candidates.append((Fraction(abs(n-m)*m+abs(h*m-b*n),n*m),j))
 best=min(candidates)[1] if candidates else ''
 if best:pairs[i]=best
rows={r['gene']:r for r in csv.DictReader(open('../pairs.tsv'),delimiter='\t')}
assert {x:(r['flag'],r['order'][3:]) for x,r in rows.items()}=={i:(f,o) for i,f,o in csv.reader(open('expected.tsv'),delimiter='\t')}
assert pairs=={x:r['control'] for x,r in rows.items() if r['control']}
for part in (True,False):
 U={i for i in pairs if (rows[i]['flag']!='00')==part}
 V={pairs[i] for i in U}
 print('partial',part,len(U),len(V),len(V&rows.keys()),len({rows[i]['genome'] for i in U}),len({rows[i]['order'] for i in U}))
Q=set(pairs)|set(pairs.values())|{i for i in rows if rows[i]['flag']!='00'}
assert dict(fasta(open('../all.fa')))=={j:s for i in Q for j,s in [(i,data[i][0]),('rev'+i,data[i][0][::-1])]}
print('verified sequences',len(Q))
