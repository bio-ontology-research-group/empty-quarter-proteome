import gzip,csv,collections
rows=list(csv.reader(gzip.open('genes.gz','rt'),delimiter='\t'))
x={(r[0],r[1],int(r[2])):r for r in rows}
assert len(rows)==len(x)
a={r['g']:r for r in csv.DictReader(open('results.tsv'),delimiter='\t') if r['use']=='True'}
for strict in [False,True]:
 def ok(r,k):return r[13]==k if strict else k in r[13].split(',')
 pairs=set();same=set()
 for (g,c,i),r in x.items():
  if g not in a or not ok(r,'ko:K00404'):continue
  t=x.get((g,c,i+(1 if r[5]=='+' else -1)))
  if t and t[5]==r[5] and ok(t,'ko:K00405'):
   assert a[g]['family'] not in (t[7],r[7])
   pairs.add(g)
   if c==a[g]['c']:same.add(g)
 print(strict,len(pairs),len(same),sum(a[g]['ranked']=='True' for g in pairs))
 if not strict:assert pairs=={g for g in a if a[g]['pair']=='True'}
import numpy as np
for g in [a,{k:r for k,r in a.items() if r['hq']=='True'}]:
 v=collections.defaultdict(list)
 for k,r in g.items():v[r['order']].append(k in pairs)
 means=[np.mean(v[o]) for o in sorted(v)]
 print(len(g),len(v),np.mean(means),np.percentile(np.mean(np.random.default_rng(62).choice(means,(20000,len(v))),axis=1),[2.5,97.5]))
