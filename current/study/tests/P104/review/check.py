import csv, collections, itertools, statistics, random, sys
print(sys.version)
def table(path): return csv.DictReader(open(path),delimiter='\t')
abc={r['genome']:r for r in table('../../P064/results.tsv') if r['abc']=='True' and r['order'][3:]}
strand={(r['genome'],r['contig'],r['index']):r['strand'] for r in table('../../P040/windows') if r['offset']=='0'}
hits=collections.defaultdict(list)
for row in csv.reader(open('hits'),delimiter='\t'):
 if row[13]=='ko:K00928': hits[row[0]].append(row)
def local(x,r): return x[1]==r['contig'] and abs(int(x[2])-int(r['idx']))<=5
assert local([0,'a',6],dict(idx=1,contig='a')) and not local([0,'b',6],dict(idx=1,contig='a'))
def length(x):return (int(x[4])-int(x[3])+1)/3
def ok(x): return 300<=length(x)<=550 and 'AA_kinase' in x[14].split(',') and 'Homoserine_dh' not in x[14]
def count(gs):
 c=collections.Counter(abc[g]['order'] for g in gs)
 print(len(gs),len(c),c)
 assert len(gs)>=12 and len(c)>=6
pairs={}
for g,r in abc.items():
 if len(hits[g])==2 and sum(local(x,r) for x in hits[g])==1:
  pairs[g]=sorted(hits[g],key=lambda x:not local(x,r))
count(pairs)
pairs={g:xs for g,xs in pairs.items() if all(map(ok,xs)) and max(map(length,xs))<=1.2*min(map(length,xs))}
count(pairs)
print(collections.Counter(a[7] for a,b in pairs.values()))
def score(gs,diff=False,exact=False):
 groups=collections.defaultdict(list)
 for g in gs: groups[abc[g]['order']].append(g)
 M={}
 for a,b in itertools.combinations(groups,2):
  rows=[(pairs[g],pairs[h]) for g,h in itertools.product(groups[a],groups[b]) if not diff or g.split('__')[0]!=h.split('__')[0]]
  if rows: M[a,b]=[statistics.mean(x[i][7]==y[j][7] for x,y in rows) for i,j in itertools.product(range(2),repeat=2)]
 print(len(groups),len(M),list(map(statistics.mean,zip(*M.values()))))
 def estimate(s):
  return statistics.mean(m[2*s[a]+s[b]]-m[3-2*s[a]-s[b]] for (a,b),m in M.items())
 T=estimate(dict.fromkeys(groups,0))
 if exact:
  null=[estimate(dict(zip(groups,z))) for z in itertools.product(range(2),repeat=len(groups))]
  print(T,sum(v>=T-1e-10 for v in null),len(null))
 return T
score(pairs,exact=True)
score(pairs,True)
score([g for g in pairs if abc[g]['pass90']=='1'])
score([g for g in pairs if strand[g,abc[g]['contig'],abc[g]['idx']]==pairs[g][0][5]])
mode=statistics.mode(a[7] for a,b in pairs.values())
score([g for g in pairs if pairs[g][0][7]!=mode])
print(min(score([g for g in pairs if abc[g]['order']!=o]) for o in sorted({abc[g]['order'] for g in pairs})))
