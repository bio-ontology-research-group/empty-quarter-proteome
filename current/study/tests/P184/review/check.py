from collections import Counter,defaultdict
import gzip,os
tax={x[0]:x[-1].split(';')[3] for x in (l.strip().split('\t') for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')) if ';' in x[-1]}
w={l.split()[0] for l in open('windows')}
print(len(w.intersection(map(str.strip,open('excluded')))))
D=defaultdict(list)
for l in open('all.dom'):
 if l.startswith('#'): continue
 x=l.split()
 D[x[0]].append((x[3],int(x[17]),int(x[18]),(int(x[16])-int(x[15])+1)/int(x[5])))
for cov in [0,.7]:
 c=Counter();duals={}
 for g,h in D.items():
  hits=[x for x in h if x[-1]>=cov]
  typ=tuple(sorted(set(x[0] for x in hits)))
  if len(typ)==2:
   valid=any(a[0]!=b[0] and a[2]<b[1] for a in hits for b in hits)
   if valid:duals[g]=tax[g.split('::')[0]]
   typ='dual' if valid else 'overlap'
  c[g in w,typ]+=1
 print(c,len(set(g.split('::')[0] for g in duals)), Counter(duals.values()))
 print(duals.keys() & w)
 print(Counter(tuple(x[0] for x in sorted(D[g],key=lambda t:t[1])) for g in duals))
if os.path.exists('map.gz'):
 m=[]; n=Counter();e=set(map(str.strip,open('excluded')))
 for l in gzip.open('map.gz','rt'):
  x=l.strip().split(' ');n[x[1]]+=1
  if {'TusA','Rhodanese'}<=set(x[2].split(',')) or x[0] in duals:m.append(x)
 print(n,len(m),Counter((x[1],x[0] in e,x[0] in w,x[2],tuple(t[0] for t in D[x[0]])) for x in m))
 print(len(set(x[3] for x in m)),Counter(tax[x[0].split('::')[0]] for x in m))
 print([x for x in m if x[0] in w])
 a=[x for x in m if x[0] not in e and x[0] not in duals]
 print(len(a),len(set(x[3] for x in a)),len(set(tax[x[0].split('::')[0]] for x in a)), Counter(tuple(t[0] for t in D[x[0]] if t[-1]>=.7) for x in a),sum(x[0]==x[3] for x in a))
 print([x[0] for x in m if x[0] in e])
