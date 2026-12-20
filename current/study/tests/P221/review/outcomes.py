import gzip,collections,statistics
P=[x.split()[:4] for x in open('independent')]
assert len(P)>=40 and len(set(p[1] for p in P))>=10
ids={i for _,_,x,y in P for i in [x,y]}
positions={};tag=set();F=set()
def upstream(g,c,i,s):
 return g,c,int(i)+{'-':1,'+':-1}[s],s
assert upstream('g','c',2,'+')==('g','c',1,'+')
assert upstream('g','c',2,'-')==('g','c',3,'-')
assert upstream('g','c',2,'-')!=('g','c',3,'+')
for line in gzip.open('../bins.gz','rt'):
 g,c,i,a,b,s,id,fam,_,_,_,_,_,_,pf,_=line.split('\t')
 if id in ids:positions[id]=upstream(g,c,i,s)
 if fam.endswith('::F27Dr1_263647_7'):F.add(g)
 if sorted(pf.split(','))==['TPP_enzyme_C','TPP_enzyme_M','TPP_enzyme_N']:tag.add((g,c,int(i),s))
rows=[(o,g in F,int(positions[x] in tag),int(positions[y] in tag)) for g,o,x,y in P]
for v in [rows,[r for r in rows if r[1]],[r for r in rows if not r[1]]]:
 print(len(v),collections.Counter(r[2:] for r in v))
orders=set(r[0] for r in rows)
mean=statistics.mean
delone=[mean(x-y for o,_,x,y in rows if o!=k) for k in orders]
print(mean(x-y for o,_,x,y in rows),mean(mean(x-y for o,_,x,y in rows if o==k) for k in orders),min(delone),max(delone))
