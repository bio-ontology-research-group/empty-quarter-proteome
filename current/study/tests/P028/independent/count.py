import csv,collections
def table(path): return csv.DictReader(open(path+'.tsv'),delimiter='\t')
sp={r['genome']:(int(r['left']),int(r['tail'])) for r in table('../P027/span') if int(r['ok']) and min(int(r['left']),int(r['tail']))>=60}
p={r['genome']:r for r in table('pairs') if r['genome'] in sp}
def fasta(path):return {s.split()[0]:''.join(s.split()[1:]) for s in open(path+'.fa').read().split('>')[1:]}
q=fasta('q'); f=fasta('full'); e=fasta('ends')
for g,(a,b) in sp.items():
 assert f['L_'+g][:a]==e['N_'+g] and f['L_'+g][-b:]==e['C_'+g]
h=collections.defaultdict(set)
for line in open('hits.tsv'):
 u,v,i,l,c,ev,sc,a,b,x,y=line.split()
 if float(ev)*len(q)<=.01 and int(l)>=50 and 2*(int(b)-int(a)+1)>=len(q[u]):h[v[2:]].add((v[0],u))
dom=collections.defaultdict(list);positive=set()
for line in open('domains'):
 if line.startswith('#'):continue
 t=line.split(); k=t[0]; g=k[2:]
 assert min(float(t[7]),float(t[13]))>=31.5
 if k in q:positive.add(k);continue
 if k.startswith('L_'):
  a,b=sp[g]
  for j,m in [(17,'ali'),(19,'env')]:
   side='N' if int(t[j+1])<=a else 'C' if int(t[j])>int(t[2])-b else 'X'
   dom[g,m].append(side)
 else:dom[g,'split'].append(k[0])
print(len(q),len(positive),sum(map(len,h.values())))
for group in ('ok','eligible','first'):
 gg=[g for g in p if p[g][group]=='True']
 print(group,len(gg),'orders',len(set(p[g]['order'] for g in gg)))
 for m in ['split','ali','env']:print(m,collections.Counter(''.join(sorted(dom[g,m])) for g in gg))
 for own in [False,True]:
  print('own',own,collections.Counter(''.join(sorted({s for s,u in h[g] if not own or u==p[g]['neighbour']})) for g in gg))
 print('positive neighbours',sum(p[g]['neighbour'] in positive for g in gg))
