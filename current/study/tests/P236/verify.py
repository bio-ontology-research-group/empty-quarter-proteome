import csv,gzip,collections
def rows(file):
 return [l.split() for l in open(file) if not l.startswith('#')]
a=rows('pool.dom'); b=rows('review/full.dom')
assert len(a)==len(b)==15
assert {(x[0],x[3],*x[15:19]) for x in a}=={(x[3],x[0],*x[15:19]) for x in b}
assert all(x[3]=='HxlR' and (int(x[16])-int(x[15])+1)>=.7*91 for x in a)
p=rows('positive.dom')
assert len(p)==1 and p[0][3]=='SCP2' and int(p[0][16])-int(p[0][15])+1>=71
t=list(csv.reader(gzip.open('calls.gz','rt'),delimiter='\t'))
genes={x[0] for x in a}
counts=collections.Counter(x[0] for x in t)
u=[x for x in t if x[6] in genes]
assert len(u)==15 and sum(counts[x[0]]>1 for x in u)==2
assert collections.Counter(x[14] for x in u)=={'HxlR,SCP2':9,'HxlR':6}
assert len({x[0] for x in u})==15
print('15 aligned spans agree, none reversed, 9 joint labels, two bins with additional copies, positive control',p[0][17:19])
