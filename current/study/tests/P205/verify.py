import gzip,collections,itertools
from decimal import Decimal
tax={}
for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv').readlines()[1:]:
 g,a,b,t=l.strip().split('\t')
 tax[g]=(t.split(';')[5],5*Decimal(b)-Decimal(a),t.split(';')[1])
raw=gzip.open('members.gz','rt').read().split('>')[1:]
assert raw[0].strip()==open('ids').read().strip()
data=[]
copies=collections.Counter(rec.split("::")[0] for rec in raw[1:])
for rec in raw[1:]:
 h,*s=rec.splitlines()
 g=h.partition('::')[0]
 s=''.join(s).removesuffix('*')
 if copies[g]>1:print("multi",h.split()[0]);continue
 if 'partial=00;' not in h:print('excluded',h.split()[0],h.split('partial=')[1][:2]);continue
 if set(s)-set("ACDEFGHIKLMNPQRSTVWY"):print("ambiguous",g,s);continue
 assert s.isalpha() and s.isupper()
 c=[i for i,x in enumerate(s) if x=='C']
 assert all(b-a!=3 for a,b in itertools.combinations(c,2))
 data.append((*tax[g],g,len(s),len(c)))
assert len({r[3] for r in data})==31
print(collections.Counter(r[-1] for r in data),min(r[-2] for r in data),max(r[-2] for r in data))
for k,rs in itertools.groupby(sorted(data),key=lambda r:r[0]):
 if k=="g__":print("unnamed",len(list(rs)));continue
 r=next(rs);print(k,r[3],r[-1]);assert r[-1]==1 and r[3]+'::' in open('result.log').read()
